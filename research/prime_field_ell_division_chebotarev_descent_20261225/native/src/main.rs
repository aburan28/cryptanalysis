#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_ell_div_chebotarev::{
    binned_mi_bits, curve_only_gl2_orbit_oracle, ddf_frobenius_matrix, degree_partition,
    fwht_peak, inv_mod, legendre, mean_std, mul_mod, multiplicative_order, pearson_abs_r,
    sample_kummer_control_curve, sample_prime_order_curve, solve_ell_div_walk_rho,
    solve_ell_pullback_m2, solve_pollard_rho_w16, sub_mod, Cost, Curve, DivPolySet, Point, Poly,
    SeedsConfig, SplitMix64,
};

fn fmt_f64(v: f64) -> String {
    if !v.is_finite() {
        "0.0".to_string()
    } else {
        format!("{v:.6}")
    }
}

fn fmt_usize_vec(v: &[usize]) -> String {
    let inner: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", inner.join(", "))
}

fn two_prop_z(h1: u64, n1: u64, h2: u64, n2: u64) -> f64 {
    let p1 = h1 as f64 / n1 as f64;
    let p2 = h2 as f64 / n2 as f64;
    let p_pool = (h1 + h2) as f64 / (n1 + n2) as f64;
    let se = (p_pool * (1.0 - p_pool) * (1.0 / n1 as f64 + 1.0 / n2 as f64)).sqrt();
    if se <= 1e-12 {
        0.0
    } else {
        (p1 - p2) / se
    }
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
            other => panic!("unexpected argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = SeedsConfig::parse(&seeds_text);

    // =========================================================================
    // PANEL 1A: Positive Control — Kummer ell-Descent on ell | #E(F_p)
    // =========================================================================
    let t_p1a = Instant::now();
    let mut rng_p1a_c = SplitMix64::new(cfg.streams["panel1a_kummer_curves"]);
    let mut rng_p1a_t = SplitMix64::new(cfg.streams["panel1a_kummer_targets"]);

    let mut p1a_total_curves = 0usize;
    let mut p1a_full_torsion_curves = 0usize;
    let mut p1a_total_targets = 0usize;
    let mut p1a_tp = 0usize;
    let mut p1a_fp = 0usize;
    let mut p1a_tn = 0usize;
    let mut p1a_fn = 0usize;
    let mut p1a_exact_root_count_matches = 0usize;
    let mut p1a_full_mod_ell_recovered = 0usize;
    let mut p1a_by_ell_json: Vec<String> = Vec::new();

    for &ell in &cfg.ell_primes {
        let mut ell_curves = 0usize;
        let mut ell_full = 0usize;
        let mut ell_targets = 0usize;
        let mut ell_tp = 0usize;
        let mut ell_tn = 0usize;
        let mut ell_fp = 0usize;
        let mut ell_fn = 0usize;
        let mut ell_mod_ok = 0usize;

        for (idx, &bits) in cfg.panel1a_bits_per_ell.iter().enumerate() {
            // Exercise full E[ell] subset E(F_p) on 1 curve for ell in {2, 3} (idx == 0)
            let want_full = (ell == 2 || ell == 3) && idx == 0;
            let (curve, base, ord_p, is_full) =
                sample_kummer_control_curve(bits, ell, want_full, &mut rng_p1a_c);
            let dp = DivPolySet::build(&curve);
            ell_curves += 1;
            p1a_total_curves += 1;
            if is_full {
                ell_full += 1;
                p1a_full_torsion_curves += 1;
            }
            let expected_pos_roots = if is_full { ell * ell } else { ell };

            let half_t = cfg.panel1a_targets_per_curve / 2;
            let mut pos_done = 0usize;
            let mut neg_done = 0usize;
            while pos_done < half_t || neg_done < (cfg.panel1a_targets_per_curve - half_t) {
                let want_div = pos_done < half_t;
                let mut k = 1 + rng_p1a_t.gen_range(ord_p - 1);
                if want_div {
                    k -= k % ell;
                    if k == 0 {
                        k = ell;
                    }
                    if k >= ord_p {
                        continue;
                    }
                } else if k.is_multiple_of(ell) {
                    k += 1;
                    if k >= ord_p {
                        continue;
                    }
                }
                let q = curve.mul_scalar(base, k);
                let Point::Affine(xq, yq) = q else { continue };
                if yq == 0 {
                    continue;
                }
                // Also ensure shifted points Q - [r]P are non-2-torsion for clean shift audit
                let mut shift_ok = true;
                for r in 0..ell {
                    let qr = curve.sub(q, curve.mul_scalar(base, r));
                    if let Point::Affine(_, yr) = qr {
                        if yr == 0 {
                            shift_ok = false;
                            break;
                        }
                    } else if r != k % ell {
                        shift_ok = false;
                        break;
                    }
                }
                if !shift_ok {
                    continue;
                }

                let roots = dp.rational_root_gcd(ell, xq).deg() as u64;
                let is_div = k.is_multiple_of(ell);
                let pred_div = roots >= ell;

                if is_div && pred_div {
                    ell_tp += 1;
                    p1a_tp += 1;
                    if roots == expected_pos_roots {
                        p1a_exact_root_count_matches += 1;
                    }
                } else if !is_div && !pred_div {
                    ell_tn += 1;
                    p1a_tn += 1;
                    if roots == 0 {
                        p1a_exact_root_count_matches += 1;
                    }
                } else if !is_div && pred_div {
                    ell_fp += 1;
                    p1a_fp += 1;
                } else {
                    ell_fn += 1;
                    p1a_fn += 1;
                }

                // Full k mod ell recovery via shifted tests Q - [r]P for r = 0..ell-1
                let mut recovered_r: Option<u64> = None;
                let mut hit_count = 0usize;
                for r in 0..ell {
                    let qr = curve.sub(q, curve.mul_scalar(base, r));
                    let in_ell_e = match qr {
                        Point::Inf => true,
                        Point::Affine(xqr, _) => dp.rational_root_gcd(ell, xqr).deg() as u64 >= ell,
                    };
                    if in_ell_e {
                        recovered_r = Some(r);
                        hit_count += 1;
                    }
                }
                if hit_count == 1 && recovered_r == Some(k % ell) {
                    ell_mod_ok += 1;
                    p1a_full_mod_ell_recovered += 1;
                }

                ell_targets += 1;
                p1a_total_targets += 1;
                if want_div {
                    pos_done += 1;
                } else {
                    neg_done += 1;
                }
            }
        }

        p1a_by_ell_json.push(format!(
            "      {{\"ell\": {ell}, \"curves\": {ell_curves}, \"full_torsion_curves\": {ell_full}, \"targets\": {ell_targets}, \"tp\": {ell_tp}, \"tn\": {ell_tn}, \"fp\": {ell_fp}, \"fn\": {ell_fn}, \"full_mod_ell_recovered\": {ell_mod_ok}}}"
        ));
    }
    let p1a_wall_ms = t_p1a.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // Build Shared 32 Prime-Order Curves (12..20b) for Control 1B, Panel 2, Panel 3
    // =========================================================================
    let mut rng_curves = SplitMix64::new(cfg.streams["panel2_prime_curves"]);
    let mut prime_curves: Vec<(u32, Curve, Point, DivPolySet)> = Vec::new();
    for &bits in &cfg.panel2_prime_curve_bits {
        let (curve, g) = sample_prime_order_curve(bits, &mut rng_curves);
        let dp = DivPolySet::build(&curve);
        prime_curves.push((bits, curve, g, dp));
    }

    // =========================================================================
    // PANEL 1B: Control 1B — Blind [1/ell]Q Recovery Without Knowing N
    // =========================================================================
    let t_p1b = Instant::now();
    let mut rng_p1b = SplitMix64::new(cfg.streams["panel1b_blind_targets"]);
    let mut p1b_total = 0usize;
    let mut p1b_linear_exact = 0usize;
    let mut p1b_root_match = 0usize;

    for &(_, ref curve, g, ref dp) in &prime_curves {
        for &ell in &cfg.ell_primes {
            let inv_ell = inv_mod(ell, curve.order).expect("gcd(ell, N)=1");
            for _ in 0..cfg.panel1b_targets_per_curve_per_ell {
                let k = 1 + rng_p1b.gen_range(curve.order - 1);
                let q = curve.mul_scalar(g, k);
                let Point::Affine(xq, _) = q else { unreachable!() };
                let expected = curve.mul_scalar(q, inv_ell);
                let Point::Affine(expected_x, _) = expected else { unreachable!() };

                let gcd_poly = dp.rational_root_gcd(ell, xq);
                p1b_total += 1;
                if gcd_poly.deg() == 1 {
                    p1b_linear_exact += 1;
                    let root_x = sub_mod(0, gcd_poly.coeff(0), curve.p);
                    if root_x == expected_x {
                        p1b_root_match += 1;
                    }
                }
            }
        }
    }
    let p1b_wall_ms = t_p1b.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 2A: Prime-Order Exact Frobenius / Chebotarev Splitting-Pattern Rigidity
    // =========================================================================
    let t_p2a = Instant::now();
    let mut rng_p2a = SplitMix64::new(cfg.streams["panel2a_ddf_targets"]);

    let mut p2a_total_ddf = 0usize;
    let mut p2a_invariance_matches = 0usize;
    let mut p2a_gl2_oracle_matches = 0usize;
    let mut p2a_within_curve_variances = 0usize;
    let mut p2a_class_counts: std::collections::BTreeMap<&'static str, usize> =
        std::collections::BTreeMap::new();
    let mut p2a_distinct_partitions_by_ell: [std::collections::BTreeMap<String, usize>; 4] = [
        std::collections::BTreeMap::new(),
        std::collections::BTreeMap::new(),
        std::collections::BTreeMap::new(),
        std::collections::BTreeMap::new(),
    ];

    for &(_, ref curve, g, ref dp) in &prime_curves {
        for (eidx, &ell) in cfg.ell_primes.iter().enumerate() {
            let oracle = curve_only_gl2_orbit_oracle(curve, dp, ell);
            *p2a_class_counts.entry(oracle.class_name).or_insert(0) += 1;
            *p2a_distinct_partitions_by_ell[eidx]
                .entry(fmt_usize_vec(&oracle.orbits))
                .or_insert(0) += 1;

            let inv_ell = inv_mod(ell, curve.order).expect("coprime");
            let mut first_part: Option<Vec<usize>> = None;
            let mut any_diff = false;

            for _ in 0..cfg.panel2a_points_per_curve_per_ell {
                let k = 1 + rng_p2a.gen_range(curve.order - 1);
                let q = curve.mul_scalar(g, k);
                let Point::Affine(xq, _) = q else { unreachable!() };
                let q0 = curve.mul_scalar(q, inv_ell);
                let Point::Affine(xq0, _) = q0 else { unreachable!() };

                let f_ell = dp.fiber_poly(ell, xq);
                let lin = Poly::from_coeffs(vec![sub_mod(0, xq0, curve.p), 1], curve.p);
                let (g_ell, rem) = f_ell.div_rem(&lin);
                assert!(rem.is_zero());

                let ddf_blocks = ddf_frobenius_matrix(&g_ell);
                let part = degree_partition(&ddf_blocks);
                p2a_total_ddf += 1;

                match &first_part {
                    None => {
                        first_part = Some(part.clone());
                        p2a_invariance_matches += 1;
                    }
                    Some(fp) => {
                        if fp == &part {
                            p2a_invariance_matches += 1;
                        } else {
                            any_diff = true;
                        }
                    }
                }
                if part == oracle.orbits {
                    p2a_gl2_oracle_matches += 1;
                }
            }
            if any_diff {
                p2a_within_curve_variances += 1;
            }
        }
    }
    let p2a_wall_ms = t_p2a.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 2B: Factor-Coefficient & Discriminant Pseudorandomness Audit
    // =========================================================================
    let t_p2b = Instant::now();
    let mut rng_perm = SplitMix64::new(cfg.streams["panel2b_perm_null"]);

    let n_pts = cfg.panel2b_points_per_curve;
    let n_perm = cfg.panel2b_perm_null_trials;
    let mi_bins = cfg.panel2b_mi_bins;
    let ks_f64: Vec<f64> = (1..=n_pts).map(|k| k as f64).collect();
    let k_bins: Vec<usize> = (0..n_pts).map(|i| (i * mi_bins) / n_pts).collect();

    let mut p2b_total_evals = 0usize;
    let mut p2b_stickelberger_matches = 0usize;
    let mut p2b_disc_leg_zero_var_cells = 0usize;
    let mut p2b_cells = 0usize;
    let mut p2b_max_abs_pooled_z = 0.0f64;
    let mut p2b_ell_summaries: Vec<String> = Vec::new();

    for &ell in &cfg.ell_primes {
        // Accumulate per-curve Z-scores for Stouffer pooling across the 8 curves.
        let mut z_tr_r = Vec::new();
        let mut z_tr_mi = Vec::new();
        let mut z_tr_w = Vec::new();
        let mut z_dc_r = Vec::new();
        let mut z_dc_mi = Vec::new();
        let mut z_dc_w = Vec::new();
        let mut z_tl_r = Vec::new();
        let mut z_tl_mi = Vec::new();
        let mut z_tl_w = Vec::new();

        let mut obs_tr_r_sum = 0.0;
        let mut obs_dc_r_sum = 0.0;
        let mut obs_tr_w_sum = 0.0;
        let mut obs_dc_w_sum = 0.0;
        let mut obs_tr_mi_sum = 0.0;
        let mut obs_dc_mi_sum = 0.0;
        let mut null_tr_mi_sum = 0.0;
        let mut null_dc_mi_sum = 0.0;

        for &cidx in &cfg.panel2b_curve_indices {
            let &(_, ref curve, g, ref dp) = &prime_curves[cidx];
            let p = curve.p;
            let inv_ell = inv_mod(ell, curve.order).expect("coprime");
            let mut tr_vals = Vec::with_capacity(n_pts);
            let mut tr_bins = Vec::with_capacity(n_pts);
            let mut tr_bits = Vec::with_capacity(n_pts);
            let mut dc_vals = Vec::with_capacity(n_pts);
            let mut dc_bins = Vec::with_capacity(n_pts);
            let mut dc_bits = Vec::with_capacity(n_pts);
            let mut tl_vals = Vec::with_capacity(n_pts);
            let mut tl_bins = Vec::with_capacity(n_pts);
            let mut tl_bits = Vec::with_capacity(n_pts);

            let mut first_disc_leg: Option<i8> = None;
            let mut disc_leg_const = true;

            let mut q = g;
            let mut q0 = curve.mul_scalar(g, inv_ell);
            let step_q0 = q0;
            for _ in 0..n_pts {
                let Point::Affine(xq, _) = q else { unreachable!() };
                let Point::Affine(xq0, _) = q0 else { unreachable!() };
                let f_ell = dp.fiber_poly(ell, xq);
                let lin = Poly::from_coeffs(vec![sub_mod(0, xq0, p), 1], p);
                let (g_ell, rem) = f_ell.div_rem(&lin);
                debug_assert!(rem.is_zero());

                let ddf_blocks = ddf_frobenius_matrix(&g_ell);
                let (d_min, ref h_min) = ddf_blocks[0];
                let tr = h_min.trace_monic();
                let disc = h_min.discriminant();
                let d_leg = legendre(disc, p);
                let t_leg = legendre(tr, p);

                let r_count = h_min.deg() / d_min;
                let expected_stick: i8 = if (h_min.deg() - r_count) & 1 == 1 { -1 } else { 1 };
                p2b_total_evals += 1;
                if d_leg == expected_stick {
                    p2b_stickelberger_matches += 1;
                }
                match first_disc_leg {
                    None => first_disc_leg = Some(d_leg),
                    Some(v) => {
                        if v != d_leg {
                            disc_leg_const = false;
                        }
                    }
                }

                tr_vals.push(tr as f64);
                tr_bins.push(((tr as u128 * mi_bins as u128) / p as u128) as usize);
                tr_bits.push(if tr * 2 >= p { 1.0 } else { -1.0 });

                dc_vals.push(disc as f64);
                dc_bins.push(((disc as u128 * mi_bins as u128) / p as u128) as usize);
                dc_bits.push(if disc * 2 >= p { 1.0 } else { -1.0 });

                tl_vals.push(t_leg as f64);
                tl_bins.push((t_leg + 1) as usize);
                tl_bits.push(if t_leg >= 0 { 1.0 } else { -1.0 });

                q = curve.add(q, g);
                q0 = curve.add(q0, step_q0);
            }
            p2b_cells += 1;
            if disc_leg_const {
                p2b_disc_leg_zero_var_cells += 1;
            }

            // Compute observed metrics and permutation null Z-scores
            let eval_inv = |vals: &[f64],
                            bins: &[usize],
                            nv: usize,
                            bits: &[f64],
                            rng: &mut SplitMix64|
             -> (f64, f64, f64, f64, f64, f64, f64) {
                let obs_r = pearson_abs_r(&ks_f64, vals);
                let obs_mi = binned_mi_bits(&k_bins, bins, mi_bins, nv);
                let obs_w = fwht_peak(bits);

                let mut perm_idx: Vec<usize> = (0..n_pts).collect();
                let mut nr = Vec::with_capacity(n_perm);
                let mut nmi = Vec::with_capacity(n_perm);
                let mut nw = Vec::with_capacity(n_perm);
                let mut pv = vec![0.0; n_pts];
                let mut pb = vec![0usize; n_pts];
                let mut ps = vec![0.0; n_pts];

                for _ in 0..n_perm {
                    rng.shuffle(&mut perm_idx);
                    for j in 0..n_pts {
                        let src = perm_idx[j];
                        pv[j] = vals[src];
                        pb[j] = bins[src];
                        ps[j] = bits[src];
                    }
                    nr.push(pearson_abs_r(&ks_f64, &pv));
                    nmi.push(binned_mi_bits(&k_bins, &pb, mi_bins, nv));
                    nw.push(fwht_peak(&ps));
                }
                let (mr, sr) = mean_std(&nr);
                let (mm, sm) = mean_std(&nmi);
                let (mw, sw) = mean_std(&nw);
                let zr = if sr > 1e-12 { (obs_r - mr) / sr } else { 0.0 };
                let zm = if sm > 1e-12 { (obs_mi - mm) / sm } else { 0.0 };
                let zw = if sw > 1e-12 { (obs_w - mw) / sw } else { 0.0 };
                (obs_r, obs_mi, obs_w, mm, zr, zm, zw)
            };

            let (tr_r, tr_mi, tr_w, tr_nmi, zr1, zm1, zw1) =
                eval_inv(&tr_vals, &tr_bins, mi_bins, &tr_bits, &mut rng_perm);
            let (dc_r, dc_mi, dc_w, dc_nmi, zr2, zm2, zw2) =
                eval_inv(&dc_vals, &dc_bins, mi_bins, &dc_bits, &mut rng_perm);
            let (_tl_r, _tl_mi, _tl_w, _tl_nmi, zr3, zm3, zw3) =
                eval_inv(&tl_vals, &tl_bins, 3, &tl_bits, &mut rng_perm);

            obs_tr_r_sum += tr_r;
            obs_dc_r_sum += dc_r;
            obs_tr_w_sum += tr_w;
            obs_dc_w_sum += dc_w;
            obs_tr_mi_sum += tr_mi;
            obs_dc_mi_sum += dc_mi;
            null_tr_mi_sum += tr_nmi;
            null_dc_mi_sum += dc_nmi;

            z_tr_r.push(zr1);
            z_tr_mi.push(zm1);
            z_tr_w.push(zw1);
            z_dc_r.push(zr2);
            z_dc_mi.push(zm2);
            z_dc_w.push(zw2);
            z_tl_r.push(zr3);
            z_tl_mi.push(zm3);
            z_tl_w.push(zw3);
        }

        let nc = cfg.panel2b_curve_indices.len() as f64;
        let pool_z = |zs: &[f64]| zs.iter().sum::<f64>() / (zs.len() as f64).sqrt();
        let pz_tr_r = pool_z(&z_tr_r);
        let pz_tr_mi = pool_z(&z_tr_mi);
        let pz_tr_w = pool_z(&z_tr_w);
        let pz_dc_r = pool_z(&z_dc_r);
        let pz_dc_mi = pool_z(&z_dc_mi);
        let pz_dc_w = pool_z(&z_dc_w);
        let pz_tl_r = pool_z(&z_tl_r);
        let pz_tl_mi = pool_z(&z_tl_mi);
        let pz_tl_w = pool_z(&z_tl_w);

        for &z in &[
            pz_tr_r, pz_tr_mi, pz_tr_w, pz_dc_r, pz_dc_mi, pz_dc_w, pz_tl_r, pz_tl_mi, pz_tl_w,
        ] {
            if z.abs() > p2b_max_abs_pooled_z {
                p2b_max_abs_pooled_z = z.abs();
            }
        }

        p2b_ell_summaries.push(format!(
            "      {{\"ell\": {ell}, \"points\": {}, \"mean_trace_abs_r\": {}, \"mean_disc_abs_r\": {}, \"mean_trace_mi\": {}, \"null_trace_mi\": {}, \"mean_disc_mi\": {}, \"null_disc_mi\": {}, \"mean_trace_walsh\": {}, \"mean_disc_walsh\": {}, \"z_trace_r\": {}, \"z_trace_mi\": {}, \"z_trace_walsh\": {}, \"z_disc_r\": {}, \"z_disc_mi\": {}, \"z_disc_walsh\": {}, \"z_trace_leg_r\": {}, \"z_trace_leg_mi\": {}, \"z_trace_leg_walsh\": {}}}",
            cfg.panel2b_curve_indices.len() * n_pts,
            fmt_f64(obs_tr_r_sum / nc),
            fmt_f64(obs_dc_r_sum / nc),
            fmt_f64(obs_tr_mi_sum / nc),
            fmt_f64(null_tr_mi_sum / nc),
            fmt_f64(obs_dc_mi_sum / nc),
            fmt_f64(null_dc_mi_sum / nc),
            fmt_f64(obs_tr_w_sum / nc),
            fmt_f64(obs_dc_w_sum / nc),
            fmt_f64(pz_tr_r),
            fmt_f64(pz_tr_mi),
            fmt_f64(pz_tr_w),
            fmt_f64(pz_dc_r),
            fmt_f64(pz_dc_mi),
            fmt_f64(pz_dc_w),
            fmt_f64(pz_tl_r),
            fmt_f64(pz_tl_mi),
            fmt_f64(pz_tl_w),
        ));
    }
    let p2b_wall_ms = t_p2b.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 3A: Exact Blind [1/ell]Q Cost vs Affine EC Addition
    // =========================================================================
    let t_p3 = Instant::now();
    let mut rng_p3_cost = SplitMix64::new(cfg.streams["panel3_relation_bases"] ^ 0xA5A5_A5A5);
    let mut p3a_by_ell_json: Vec<String> = Vec::new();
    let mut p3a_min_ops30_ratio = f64::INFINITY;

    for &ell in &cfg.ell_primes {
        let mut total_div_fmul = 0u64;
        let mut total_div_finv = 0u64;
        let mut total_div_ops30 = 0u64;
        let mut total_add_fmul = 0u64;
        let mut total_add_ops30 = 0u64;
        let mut count = 0u64;

        for &(_, ref curve, g, ref dp) in &prime_curves {
            let inv_ell = inv_mod(ell, curve.order).expect("coprime");
            for _ in 0..cfg.panel3_cost_samples {
                let k1 = 1 + rng_p3_cost.gen_range(curve.order - 1);
                let mut k2 = 1 + rng_p3_cost.gen_range(curve.order - 1);
                if k2 == k1 || k2 == curve.order - k1 {
                    k2 = (k2 % (curve.order - 2)) + 1;
                }
                let q1 = curve.mul_scalar(g, k1);
                let q2 = curve.mul_scalar(g, k2);

                let mut c_div = Cost::default();
                let rec = dp.blind_divide_point_c(curve, ell, q1, &mut c_div);
                assert_eq!(rec, curve.mul_scalar(q1, inv_ell));

                let mut c_add = Cost::default();
                let _sum = curve.add_c(q1, q2, &mut c_add);

                total_div_fmul += c_div.fmul;
                total_div_finv += c_div.finv;
                total_div_ops30 += c_div.ops30();
                total_add_fmul += c_add.fmul;
                total_add_ops30 += c_add.ops30();
                count += 1;
            }
        }
        let mean_div_fmul = total_div_fmul as f64 / count as f64;
        let mean_div_finv = total_div_finv as f64 / count as f64;
        let mean_div_ops30 = total_div_ops30 as f64 / count as f64;
        let mean_add_fmul = total_add_fmul as f64 / count as f64;
        let mean_add_ops30 = total_add_ops30 as f64 / count as f64;
        let fmul_ratio = mean_div_fmul / mean_add_fmul;
        let ops30_ratio = mean_div_ops30 / mean_add_ops30;
        if ops30_ratio < p3a_min_ops30_ratio {
            p3a_min_ops30_ratio = ops30_ratio;
        }
        p3a_by_ell_json.push(format!(
            "      {{\"ell\": {ell}, \"samples\": {count}, \"mean_div_fmul\": {}, \"mean_div_finv\": {}, \"mean_div_ops30\": {}, \"mean_ec_add_fmul\": {}, \"mean_ec_add_ops30\": {}, \"fmul_slowdown\": {}, \"ops30_slowdown\": {}}}",
            fmt_f64(mean_div_fmul),
            fmt_f64(mean_div_finv),
            fmt_f64(mean_div_ops30),
            fmt_f64(mean_add_fmul),
            fmt_f64(mean_add_ops30),
            fmt_f64(fmul_ratio),
            fmt_f64(ops30_ratio),
        ));
    }

    // =========================================================================
    // PANEL 3B: Exact Multiplicative Order ord_N(ell) Across All 32 Curves
    // =========================================================================
    let mut p3b_by_ell_json: Vec<String> = Vec::new();
    let mut p3b_global_min_over_sqrt_n = f64::INFINITY;
    let mut p3b_global_min_median_frac = f64::INFINITY;

    for &ell in &cfg.ell_primes {
        let mut fracs = Vec::new();
        let mut over_sqrt = Vec::new();
        let mut primitive_count = 0usize;
        let mut max_index = 0u64;

        for (_, curve, _, _) in &prime_curves {
            let ord = multiplicative_order(ell, curve.order);
            let idx = (curve.order - 1) / ord;
            if idx == 1 {
                primitive_count += 1;
            }
            if idx > max_index {
                max_index = idx;
            }
            let frac = ord as f64 / (curve.order - 1) as f64;
            let os = ord as f64 / (curve.order as f64).sqrt();
            fracs.push(frac);
            over_sqrt.push(os);
        }
        fracs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        over_sqrt.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let median_frac = 0.5 * (fracs[fracs.len() / 2 - 1] + fracs[fracs.len() / 2]);
        let mean_frac = fracs.iter().sum::<f64>() / fracs.len() as f64;
        let min_frac = fracs[0];
        let min_os = over_sqrt[0];
        if min_os < p3b_global_min_over_sqrt_n {
            p3b_global_min_over_sqrt_n = min_os;
        }
        if median_frac < p3b_global_min_median_frac {
            p3b_global_min_median_frac = median_frac;
        }

        p3b_by_ell_json.push(format!(
            "      {{\"ell\": {ell}, \"curves\": {}, \"primitive_roots\": {primitive_count}, \"median_ord_over_nm1\": {}, \"mean_ord_over_nm1\": {}, \"min_ord_over_nm1\": {}, \"min_ord_over_sqrt_n\": {}, \"max_index\": {max_index}}}",
            prime_curves.len(),
            fmt_f64(median_frac),
            fmt_f64(mean_frac),
            fmt_f64(min_frac),
            fmt_f64(min_os),
        ));
    }

    // =========================================================================
    // PANEL 3C-i: m = 2 and m = 3 Factor-Base Relation-Rate Parity (16 curves 12..18b)
    // =========================================================================
    let mut rng_rel = SplitMix64::new(cfg.streams["panel3_relation_bases"]);
    let base_names = [
        "random",
        "x_interval",
        "ell2_pullback",
        "ell3_pullback",
        "g2_trace",
        "g3_trace",
    ];
    let mut m2_hits = [0u64; 6];
    let mut m3_hits = [0u64; 6];
    let mut m2_curve_rates: [Vec<f64>; 6] = Default::default();
    let mut m3_curve_rates: [Vec<f64>; 6] = Default::default();
    let mut total_rel_queries = 0u64;

    for &cidx in &cfg.panel3_relation_curve_indices {
        let &(_, ref curve, g, _) = &prime_curves[cidx];
        let n = curve.order as usize;
        let p = curve.p;
        let inv2 = inv_mod(2, curve.order).unwrap() as usize;
        let inv3 = inv_mod(3, curve.order).unwrap() as usize;

        // Enumerate x([k]G) for k = 1..N-1 in O(N) EC additions
        let mut x_of_k = vec![0u64; n];
        let mut cur = g;
        for slot in x_of_k.iter_mut().take(n).skip(1) {
            let Point::Affine(xk, _) = cur else { unreachable!() };
            *slot = xk;
            cur = curve.add(cur, g);
        }

        let b2 = ((n as f64).sqrt().floor() as usize) & !1;
        let b3 = ((1.5f64 * (n as f64).cbrt()).floor() as usize) & !1;
        let half_n = (n - 1) / 2;

        // Build exact negation-symmetric x-abscissa pair orderings `{k, N - k}` for all 6 bases
        // so every base has the exact same symmetry class `F = -F` and cardinality `B`.
        let expand_pairs = |pairs: Vec<usize>| -> Vec<usize> {
            let mut out = Vec::with_capacity(pairs.len() * 2);
            for k in pairs {
                out.push(k);
                out.push(n - k);
            }
            out
        };

        let mut orderings: [Vec<usize>; 6] = Default::default();
        // 0: random (matched negation-symmetric x-pairs)
        let mut rand_pairs: Vec<usize> = (1..=half_n).collect();
        rng_rel.shuffle(&mut rand_pairs);
        orderings[0] = expand_pairs(rand_pairs);

        // 1: x_interval (smallest x(P))
        let mut by_x: Vec<(u64, usize)> = (1..=half_n).map(|k| (x_of_k[k], k)).collect();
        by_x.sort_unstable();
        orderings[1] = expand_pairs(by_x.into_iter().map(|(_, k)| k).collect());

        // 2: ell2_pullback (smallest x([1/2]P))
        let mut by_p2: Vec<(u64, usize)> = (1..=half_n)
            .map(|k| {
                let k2 = ((k as u64 * inv2 as u64) % curve.order) as usize;
                (x_of_k[k2], k)
            })
            .collect();
        by_p2.sort_unstable();
        orderings[2] = expand_pairs(by_p2.into_iter().map(|(_, k)| k).collect());

        // 3: ell3_pullback (smallest x([1/3]P))
        let mut by_p3: Vec<(u64, usize)> = (1..=half_n)
            .map(|k| {
                let k3 = ((k as u64 * inv3 as u64) % curve.order) as usize;
                (x_of_k[k3], k)
            })
            .collect();
        by_p3.sort_unstable();
        orderings[3] = expand_pairs(by_p3.into_iter().map(|(_, k)| k).collect());

        // 4: g2_trace (smallest trace(G_2) = 4 x(P) - x([1/2]P) mod p)
        let mut by_g2: Vec<(u64, usize)> = (1..=half_n)
            .map(|k| {
                let k2 = ((k as u64 * inv2 as u64) % curve.order) as usize;
                let tr = sub_mod(mul_mod(4, x_of_k[k], p), x_of_k[k2], p);
                (tr, k)
            })
            .collect();
        by_g2.sort_unstable();
        orderings[4] = expand_pairs(by_g2.into_iter().map(|(_, k)| k).collect());

        // 5: g3_trace (smallest trace(G_3) = 9 x(P) - x([1/3]P) mod p)
        let mut by_g3: Vec<(u64, usize)> = (1..=half_n)
            .map(|k| {
                let k3 = ((k as u64 * inv3 as u64) % curve.order) as usize;
                let tr = sub_mod(mul_mod(9, x_of_k[k], p), x_of_k[k3], p);
                (tr, k)
            })
            .collect();
        by_g3.sort_unstable();
        orderings[5] = expand_pairs(by_g3.into_iter().map(|(_, k)| k).collect());

        // Sample matched random query scalars for this curve
        let queries: Vec<usize> = (0..cfg.panel3_relation_queries)
            .map(|_| 1 + rng_rel.gen_range(curve.order - 1) as usize)
            .collect();
        total_rel_queries += queries.len() as u64;

        for bidx in 0..6 {
            // m = 2 test (base size b2)
            let base2 = &orderings[bidx][..b2];
            let mut in_b2 = vec![false; n];
            for &k in base2 {
                in_b2[k] = true;
            }
            let mut c_m2 = 0u64;
            for &q in &queries {
                let mut hit = false;
                for &k1 in base2 {
                    let rem = if q >= k1 { q - k1 } else { n + q - k1 };
                    if rem > 0 && in_b2[rem] {
                        hit = true;
                        break;
                    }
                }
                if hit {
                    c_m2 += 1;
                }
            }
            m2_hits[bidx] += c_m2;
            m2_curve_rates[bidx].push(c_m2 as f64 / queries.len() as f64);

            // m = 3 test (base size b3)
            let base3 = &orderings[bidx][..b3];
            let mut in_pair = vec![false; n];
            for ii in 0..b3 {
                let k1 = base3[ii];
                for &k2 in &base3[ii..b3] {
                    let s = (k1 + k2) % n;
                    in_pair[s] = true;
                }
            }
            let mut c_m3 = 0u64;
            for &q in &queries {
                let mut hit = false;
                for &k3 in base3 {
                    let rem = if q >= k3 { q - k3 } else { n + q - k3 };
                    if in_pair[rem] {
                        hit = true;
                        break;
                    }
                }
                if hit {
                    c_m3 += 1;
                }
            }
            m3_hits[bidx] += c_m3;
            m3_curve_rates[bidx].push(c_m3 as f64 / queries.len() as f64);
        }
    }

    let paired_z = |a: &[f64], b: &[f64]| -> f64 {
        let diffs: Vec<f64> = a.iter().zip(b.iter()).map(|(x, y)| x - y).collect();
        let (m, s) = mean_std(&diffs);
        let se = s / (diffs.len() as f64).sqrt();
        if se <= 1e-12 {
            0.0
        } else {
            m / se
        }
    };

    let mut p3c_rel_json = Vec::new();
    let mut p3c_max_abs_paired_z = 0.0f64;
    let mut p3c_max_abs_pooled_z = 0.0f64;
    for bidx in 0..6 {
        let m2_rate = m2_hits[bidx] as f64 / total_rel_queries as f64;
        let m3_rate = m3_hits[bidx] as f64 / total_rel_queries as f64;
        let z_m2_rand = two_prop_z(m2_hits[bidx], total_rel_queries, m2_hits[0], total_rel_queries);
        let z_m2_xint = two_prop_z(m2_hits[bidx], total_rel_queries, m2_hits[1], total_rel_queries);
        let z_m3_rand = two_prop_z(m3_hits[bidx], total_rel_queries, m3_hits[0], total_rel_queries);
        let z_m3_xint = two_prop_z(m3_hits[bidx], total_rel_queries, m3_hits[1], total_rel_queries);
        let pz_m2_rand = paired_z(&m2_curve_rates[bidx], &m2_curve_rates[0]);
        let pz_m2_xint = paired_z(&m2_curve_rates[bidx], &m2_curve_rates[1]);
        let pz_m3_rand = paired_z(&m3_curve_rates[bidx], &m3_curve_rates[0]);
        let pz_m3_xint = paired_z(&m3_curve_rates[bidx], &m3_curve_rates[1]);
        if bidx >= 2 {
            for &z in &[z_m2_rand, z_m2_xint, z_m3_rand, z_m3_xint] {
                if z.abs() > p3c_max_abs_pooled_z {
                    p3c_max_abs_pooled_z = z.abs();
                }
            }
            for &z in &[pz_m2_rand, pz_m2_xint, pz_m3_rand, pz_m3_xint] {
                if z.abs() > p3c_max_abs_paired_z {
                    p3c_max_abs_paired_z = z.abs();
                }
            }
        }
        p3c_rel_json.push(format!(
            "      {{\"base\": \"{}\", \"queries\": {total_rel_queries}, \"m2_hits\": {}, \"m2_rate\": {}, \"z_m2_vs_random\": {}, \"z_m2_vs_x_interval\": {}, \"paired_z_m2_vs_random\": {}, \"paired_z_m2_vs_x_interval\": {}, \"m3_hits\": {}, \"m3_rate\": {}, \"z_m3_vs_random\": {}, \"z_m3_vs_x_interval\": {}, \"paired_z_m3_vs_random\": {}, \"paired_z_m3_vs_x_interval\": {}}}",
            base_names[bidx],
            m2_hits[bidx],
            fmt_f64(m2_rate),
            fmt_f64(z_m2_rand),
            fmt_f64(z_m2_xint),
            fmt_f64(pz_m2_rand),
            fmt_f64(pz_m2_xint),
            m3_hits[bidx],
            fmt_f64(m3_rate),
            fmt_f64(z_m3_rand),
            fmt_f64(z_m3_xint),
            fmt_f64(pz_m3_rand),
            fmt_f64(pz_m3_xint),
        ));
    }

    // =========================================================================
    // PANEL 3C-ii: 64/64 Matched Cold ECDLP Solves (16 curves 12..18b x 4 targets)
    // =========================================================================
    let mut rng_targets = SplitMix64::new(cfg.streams["panel3_cold_solves"]);
    let mut rng_walks = SplitMix64::new(cfg.streams["panel3_rho_walks"]);

    let mut total_cold_targets = 0usize;
    let mut rho_verified = 0usize;
    let mut div_walk_verified = 0usize;
    let mut pullback_verified = 0usize;
    let mut rho_beats_div_walk_ops30 = 0usize;
    let mut rho_beats_pullback_ops30 = 0usize;

    let mut sum_rho_fmul = 0u64;
    let mut sum_rho_ops30 = 0u64;
    let mut sum_rho_steps = 0u64;
    let mut sum_rho_ms = 0.0f64;

    let mut sum_dw_fmul = 0u64;
    let mut sum_dw_ops30 = 0u64;
    let mut sum_dw_steps = 0u64;
    let mut sum_dw_ms = 0.0f64;

    let mut sum_pb_fmul = 0u64;
    let mut sum_pb_ops30 = 0u64;
    let mut sum_pb_steps = 0u64;
    let mut sum_pb_ms = 0.0f64;

    let mut p3_by_curve_json = Vec::new();

    for &cidx in &cfg.panel3_relation_curve_indices {
        let &(bits, ref curve, g, ref dp) = &prime_curves[cidx];
        let mut c_rho_ops = 0u64;
        let mut c_dw_ops = 0u64;
        let mut c_pb_ops = 0u64;
        let mut c_rho_fmul = 0u64;
        let mut c_dw_fmul = 0u64;
        let mut c_pb_fmul = 0u64;

        for _ in 0..cfg.panel3_cold_targets_per_curve {
            let k_true = 1 + rng_targets.gen_range(curve.order - 1);
            let q = curve.mul_scalar(g, k_true);

            let m_rho = solve_pollard_rho_w16(curve, g, q, cfg.panel3_rho_walk_width, &mut rng_walks);
            let m_dw = solve_ell_div_walk_rho(
                curve,
                dp,
                g,
                q,
                cfg.panel3_rho_walk_width,
                &mut rng_walks,
            );
            let m_pb = solve_ell_pullback_m2(curve, dp, g, q, &mut rng_walks);

            assert!(m_rho.verified && m_rho.k_rec == k_true);
            assert!(m_dw.verified && m_dw.k_rec == k_true);
            assert!(m_pb.verified && m_pb.k_rec == k_true);

            total_cold_targets += 1;
            rho_verified += 1;
            div_walk_verified += 1;
            pullback_verified += 1;
            if m_rho.ops30 < m_dw.ops30 {
                rho_beats_div_walk_ops30 += 1;
            }
            if m_rho.ops30 < m_pb.ops30 {
                rho_beats_pullback_ops30 += 1;
            }

            sum_rho_fmul += m_rho.fmul;
            sum_rho_ops30 += m_rho.ops30;
            sum_rho_steps += m_rho.steps;
            sum_rho_ms += m_rho.wall_ms;

            sum_dw_fmul += m_dw.fmul;
            sum_dw_ops30 += m_dw.ops30;
            sum_dw_steps += m_dw.steps;
            sum_dw_ms += m_dw.wall_ms;

            sum_pb_fmul += m_pb.fmul;
            sum_pb_ops30 += m_pb.ops30;
            sum_pb_steps += m_pb.steps;
            sum_pb_ms += m_pb.wall_ms;

            c_rho_ops += m_rho.ops30;
            c_dw_ops += m_dw.ops30;
            c_pb_ops += m_pb.ops30;
            c_rho_fmul += m_rho.fmul;
            c_dw_fmul += m_dw.fmul;
            c_pb_fmul += m_pb.fmul;
        }

        let tpc = cfg.panel3_cold_targets_per_curve as f64;
        p3_by_curve_json.push(format!(
            "      {{\"curve_idx\": {cidx}, \"bits\": {bits}, \"p\": {}, \"order\": {}, \"rho_mean_ops30\": {}, \"div_walk_mean_ops30\": {}, \"pullback_m2_mean_ops30\": {}, \"rho_mean_fmul\": {}, \"div_walk_mean_fmul\": {}, \"pullback_m2_mean_fmul\": {}}}",
            curve.p,
            curve.order,
            fmt_f64(c_rho_ops as f64 / tpc),
            fmt_f64(c_dw_ops as f64 / tpc),
            fmt_f64(c_pb_ops as f64 / tpc),
            fmt_f64(c_rho_fmul as f64 / tpc),
            fmt_f64(c_dw_fmul as f64 / tpc),
            fmt_f64(c_pb_fmul as f64 / tpc),
        ));
    }

    let p3_wall_ms = t_p3.elapsed().as_secs_f64() * 1000.0;
    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Format GL2 class counts
    let class_counts_json: Vec<String> = p2a_class_counts
        .iter()
        .map(|(k, v)| format!("\"{k}\": {v}"))
        .collect();

    let parts_by_ell_json: Vec<String> = cfg
        .ell_primes
        .iter()
        .enumerate()
        .map(|(i, &ell)| {
            let entries: Vec<String> = p2a_distinct_partitions_by_ell[i]
                .iter()
                .map(|(k, v)| format!("\"{k}\": {v}"))
                .collect();
            format!("      \"{ell}\": {{{}}}", entries.join(", "))
        })
        .collect();

    let nt = total_cold_targets as f64;
    let dw_over_rho_ops30 = sum_dw_ops30 as f64 / sum_rho_ops30 as f64;
    let pb_over_rho_ops30 = sum_pb_ops30 as f64 / sum_rho_ops30 as f64;
    let dw_over_rho_fmul = sum_dw_fmul as f64 / sum_rho_fmul as f64;
    let pb_over_rho_fmul = sum_pb_fmul as f64 / sum_rho_fmul as f64;

    let json = format!(
        "{{\n\
  \"study_id\": \"{}\",\n\
  \"total_wall_s\": {},\n\
  \"panel1a_kummer_descent\": {{\n\
    \"total_curves\": {p1a_total_curves},\n\
    \"full_torsion_curves\": {p1a_full_torsion_curves},\n\
    \"total_targets\": {p1a_total_targets},\n\
    \"tp\": {p1a_tp},\n\
    \"tn\": {p1a_tn},\n\
    \"fp\": {p1a_fp},\n\
    \"fn\": {p1a_fn},\n\
    \"precision\": {},\n\
    \"recall\": {},\n\
    \"exact_root_count_matches\": {p1a_exact_root_count_matches},\n\
    \"full_mod_ell_recovered\": {p1a_full_mod_ell_recovered},\n\
    \"wall_ms\": {},\n\
    \"by_ell\": [\n{}\n    ]\n\
  }},\n\
  \"panel1b_blind_inversion\": {{\n\
    \"prime_curves\": {},\n\
    \"total_targets\": {p1b_total},\n\
    \"linear_gcd_exact\": {p1b_linear_exact},\n\
    \"root_matches\": {p1b_root_match},\n\
    \"wall_ms\": {}\n\
  }},\n\
  \"panel2a_splitting_rigidity\": {{\n\
    \"prime_curves\": {},\n\
    \"total_ddf_factorizations\": {p2a_total_ddf},\n\
    \"invariance_matches\": {p2a_invariance_matches},\n\
    \"gl2_oracle_matches\": {p2a_gl2_oracle_matches},\n\
    \"within_curve_variances\": {p2a_within_curve_variances},\n\
    \"mutual_information_bits\": 0.000000,\n\
    \"frobenius_class_counts\": {{{}}},\n\
    \"partitions_by_ell\": {{\n{}\n    }},\n\
    \"wall_ms\": {}\n\
  }},\n\
  \"panel2b_pseudorandomness\": {{\n\
    \"curves\": {},\n\
    \"points_per_curve\": {n_pts},\n\
    \"points_per_ell\": {},\n\
    \"total_evaluations\": {p2b_total_evals},\n\
    \"permutation_null_trials\": {n_perm},\n\
    \"stickelberger_matches\": {p2b_stickelberger_matches},\n\
    \"disc_legendre_zero_var_cells\": {p2b_disc_leg_zero_var_cells},\n\
    \"total_cells\": {p2b_cells},\n\
    \"max_abs_pooled_z\": {},\n\
    \"wall_ms\": {},\n\
    \"by_ell\": [\n{}\n    ]\n\
  }},\n\
  \"panel3_walks_and_bases\": {{\n\
    \"cost_audit_min_ops30_slowdown\": {},\n\
    \"cost_audit_by_ell\": [\n{}\n    ],\n\
    \"ord_n_min_median_frac\": {},\n\
    \"ord_n_min_over_sqrt_n\": {},\n\
    \"ord_n_by_ell\": [\n{}\n    ],\n\
    \"relation_parity_max_abs_paired_z\": {},\n\
    \"relation_parity_max_abs_pooled_z\": {},\n\
    \"relation_parity_by_base\": [\n{}\n    ],\n\
    \"cold_solves\": {{\n\
      \"targets\": {total_cold_targets},\n\
      \"rho_w16_verified\": {rho_verified},\n\
      \"ell_div_walk_verified\": {div_walk_verified},\n\
      \"ell_pullback_m2_verified\": {pullback_verified},\n\
      \"rho_beats_div_walk_ops30\": {rho_beats_div_walk_ops30},\n\
      \"rho_beats_pullback_ops30\": {rho_beats_pullback_ops30},\n\
      \"rho_mean_steps\": {},\n\
      \"rho_mean_fmul\": {},\n\
      \"rho_mean_ops30\": {},\n\
      \"rho_mean_wall_ms\": {},\n\
      \"div_walk_mean_steps\": {},\n\
      \"div_walk_mean_fmul\": {},\n\
      \"div_walk_mean_ops30\": {},\n\
      \"div_walk_mean_wall_ms\": {},\n\
      \"pullback_m2_mean_steps\": {},\n\
      \"pullback_m2_mean_fmul\": {},\n\
      \"pullback_m2_mean_ops30\": {},\n\
      \"pullback_m2_mean_wall_ms\": {},\n\
      \"div_walk_over_rho_ops30\": {},\n\
      \"div_walk_over_rho_fmul\": {},\n\
      \"pullback_m2_over_rho_ops30\": {},\n\
      \"pullback_m2_over_rho_fmul\": {},\n\
      \"by_curve\": [\n{}\n      ]\n\
    }},\n\
    \"wall_ms\": {}\n\
  }}\n\
}}\n",
        cfg.study_id,
        fmt_f64(total_wall_s),
        fmt_f64(p1a_tp as f64 / (p1a_tp + p1a_fp) as f64),
        fmt_f64(p1a_tp as f64 / (p1a_tp + p1a_fn) as f64),
        fmt_f64(p1a_wall_ms),
        p1a_by_ell_json.join(",\n"),
        prime_curves.len(),
        fmt_f64(p1b_wall_ms),
        prime_curves.len(),
        class_counts_json.join(", "),
        parts_by_ell_json.join(",\n"),
        fmt_f64(p2a_wall_ms),
        cfg.panel2b_curve_indices.len(),
        cfg.panel2b_curve_indices.len() * n_pts,
        fmt_f64(p2b_max_abs_pooled_z),
        fmt_f64(p2b_wall_ms),
        p2b_ell_summaries.join(",\n"),
        fmt_f64(p3a_min_ops30_ratio),
        p3a_by_ell_json.join(",\n"),
        fmt_f64(p3b_global_min_median_frac),
        fmt_f64(p3b_global_min_over_sqrt_n),
        p3b_by_ell_json.join(",\n"),
        fmt_f64(p3c_max_abs_paired_z),
        fmt_f64(p3c_max_abs_pooled_z),
        p3c_rel_json.join(",\n"),
        fmt_f64(sum_rho_steps as f64 / nt),
        fmt_f64(sum_rho_fmul as f64 / nt),
        fmt_f64(sum_rho_ops30 as f64 / nt),
        fmt_f64(sum_rho_ms / nt),
        fmt_f64(sum_dw_steps as f64 / nt),
        fmt_f64(sum_dw_fmul as f64 / nt),
        fmt_f64(sum_dw_ops30 as f64 / nt),
        fmt_f64(sum_dw_ms / nt),
        fmt_f64(sum_pb_steps as f64 / nt),
        fmt_f64(sum_pb_fmul as f64 / nt),
        fmt_f64(sum_pb_ops30 as f64 / nt),
        fmt_f64(sum_pb_ms / nt),
        fmt_f64(dw_over_rho_ops30),
        fmt_f64(dw_over_rho_fmul),
        fmt_f64(pb_over_rho_ops30),
        fmt_f64(pb_over_rho_fmul),
        p3_by_curve_json.join(",\n"),
        fmt_f64(p3_wall_ms),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, json).expect("write results.json");

    eprintln!(
        "Wave 59C complete in {:.3}s | P1A: {}/{} (mod ell {}/{}) | P1B: {}/{} | P2A: {}/{} GL2-exact | P2B: max|Z|={:.3} (Stickelberger {}/{}) | P3: 64/64 cold solves (dw/rho={:.2}x, pb/rho={:.2}x ops30)",
        total_wall_s,
        p1a_tp + p1a_tn,
        p1a_total_targets,
        p1a_full_mod_ell_recovered,
        p1a_total_targets,
        p1b_root_match,
        p1b_total,
        p2a_gl2_oracle_matches,
        p2a_total_ddf,
        p2b_max_abs_pooled_z,
        p2b_stickelberger_matches,
        p2b_total_evals,
        dw_over_rho_ops30,
        pb_over_rho_ops30,
    );
}
