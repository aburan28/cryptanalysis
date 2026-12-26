#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_schoof_elkies_asym::{
    analyze_elkies_atkin, compute_blindness_stats, ell_division_fp_roots,
    generate_composite_curve, generate_prime_order_curve, inv_mod_general, legendre_raw,
    ols_log2_fit, pohlig_hellman_mod_ell, pollard_rho_w16, schoof_count_order, sub_mod,
    CostCounter, DivPolys, MulMap, Point, Poly, SplitMix64,
};

// ---------------------------------------------------------------------------
// Minimal Zero-Dep SEEDS.json Parser
// ---------------------------------------------------------------------------

struct SeedsConfig {
    stream_p1a_curves: u64,
    stream_p1b_curves: u64,
    stream_p1b_targets: u64,
    stream_p2a_targets: u64,
    stream_p2b_points: u64,
    stream_p3_targets: u64,
    stream_p3_walks: u64,
    torsion_primes: Vec<u64>,
    odd_torsion_primes: Vec<u64>,
    p1a_bits: Vec<u32>,
    p1b_bits: Vec<u32>,
    required_divisor: u64,
    p1b_targets_per_curve_per_ell: usize,
    p2a_targets_per_residue: usize,
    p2b_points_per_curve: usize,
    schoof_timing_repeats: usize,
    rho_targets_low: usize,
    rho_targets_high: usize,
    rho_high_start_index: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|ch: char| !ch.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest[lb..].find(']').unwrap();
    let body = &rest[lb + 1..lb + rb];
    body.split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().unwrap())
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        stream_p1a_curves: extract_u64(&text, "panel1a_prime_curves"),
        stream_p1b_curves: extract_u64(&text, "panel1b_composite_curves"),
        stream_p1b_targets: extract_u64(&text, "panel1b_ph_targets"),
        stream_p2a_targets: extract_u64(&text, "panel2a_div_targets"),
        stream_p2b_points: extract_u64(&text, "panel2b_blindness_points"),
        stream_p3_targets: extract_u64(&text, "panel3_rho_targets"),
        stream_p3_walks: extract_u64(&text, "panel3_rho_walks"),
        torsion_primes: extract_u64_array(&text, "torsion_primes"),
        odd_torsion_primes: extract_u64_array(&text, "odd_torsion_primes"),
        p1a_bits: extract_u64_array(&text, "panel1a_prime_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        p1b_bits: extract_u64_array(&text, "panel1b_composite_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        required_divisor: extract_u64(&text, "required_divisor"),
        p1b_targets_per_curve_per_ell: extract_u64(&text, "targets_per_curve_per_ell") as usize,
        p2a_targets_per_residue: extract_u64(&text, "div_targets_per_residue_class") as usize,
        p2b_points_per_curve: extract_u64(&text, "blindness_points_per_curve") as usize,
        schoof_timing_repeats: extract_u64(&text, "schoof_timing_repeats") as usize,
        rho_targets_low: extract_u64(&text, "rho_targets_per_curve_low") as usize,
        rho_targets_high: extract_u64(&text, "rho_targets_per_curve_high") as usize,
        rho_high_start_index: extract_u64(&text, "rho_high_start_index") as usize,
    }
}

fn median_f64(mut vals: Vec<f64>) -> f64 {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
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
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let t_total = Instant::now();
    let cfg = load_seeds(Path::new(&seeds_path));

    // =========================================================================
    // PANEL 1A: Live Zero-Dep Schoof Trace Recovery & Elkies-Atkin Splitting
    // =========================================================================
    let mut rng_p1a = SplitMix64::new(cfg.stream_p1a_curves);
    let mut prime_curves = Vec::with_capacity(cfg.p1a_bits.len());
    for &bits in &cfg.p1a_bits {
        prime_curves.push(generate_prime_order_curve(bits, &mut rng_p1a));
    }

    let mut p1a_rows_json = Vec::new();
    let mut p1a_order_exact = 0usize;
    let mut p1a_ea_total = 0usize;
    let mut p1a_ea_matched = 0usize;
    let mut p1a_elkies_split = 0usize;
    let mut p1a_elkies_ramified = 0usize;
    let mut p1a_atkin_inert = 0usize;

    // Cache DivPolys, MulMaps, and Elkies/Atkin factors per curve for Panels 2 & 3
    let mut curve_divs: Vec<DivPolys> = Vec::with_capacity(prime_curves.len());
    let mut curve_maps: Vec<Vec<MulMap>> = Vec::with_capacity(prime_curves.len());
    let mut curve_ea: Vec<Vec<prime_schoof_elkies_asym::ElkiesPairResult>> =
        Vec::with_capacity(prime_curves.len());
    let mut schoof_timings_ms: Vec<f64> = Vec::with_capacity(prime_curves.len());
    let mut schoof_ops30: Vec<u64> = Vec::with_capacity(prime_curves.len());
    let mut schoof_fmul: Vec<u64> = Vec::with_capacity(prime_curves.len());
    let mut schoof_finv: Vec<u64> = Vec::with_capacity(prime_curves.len());

    let max_ell = *cfg.torsion_primes.iter().max().unwrap() as usize;

    for (idx, inst) in prime_curves.iter().enumerate() {
        let mut repeat_ms = Vec::with_capacity(cfg.schoof_timing_repeats);
        let mut sr_last = None;
        for _ in 0..cfg.schoof_timing_repeats {
            let t0 = Instant::now();
            let sr = schoof_count_order(&inst.curve, &cfg.torsion_primes);
            repeat_ms.push(t0.elapsed().as_secs_f64() * 1000.0);
            sr_last = Some(sr);
        }
        let sr = sr_last.unwrap();
        let med_ms = median_f64(repeat_ms);
        schoof_timings_ms.push(med_ms);
        schoof_ops30.push(sr.ops30);
        schoof_fmul.push(sr.fmul);
        schoof_finv.push(sr.finv);

        let exact_match = sr.order_schoof == inst.order_n && sr.trace_crt == inst.trace_exact;
        if exact_match {
            p1a_order_exact += 1;
        }

        let mut c = CostCounter::default();
        let div = DivPolys::build(&inst.curve, max_ell + 2, &mut c);
        let mut maps = vec![
            MulMap {
                nx: Poly::zero(),
                dx: Poly::zero(),
                ny: Poly::zero(),
                dy: Poly::zero(),
            };
            max_ell + 1
        ];
        for (m, slot) in maps.iter_mut().enumerate().skip(1) {
            *slot = div.mul_map(m, &mut c);
        }

        let mut ea_list = Vec::new();
        let mut ea_labels = Vec::new();
        for &(ell, t_ell) in &sr.trace_mod {
            if ell == 2 {
                continue;
            }
            let ea = analyze_elkies_atkin(&inst.curve, &div, &maps, ell, t_ell, &mut rng_p1a);
            p1a_ea_total += 1;
            if ea.criterion_matches {
                p1a_ea_matched += 1;
            }
            match ea.legendre_disc {
                1 => p1a_elkies_split += 1,
                0 => p1a_elkies_ramified += 1,
                -1 => p1a_atkin_inert += 1,
                _ => unreachable!(),
            }
            ea_labels.push(format!(
                "{{\"ell\":{},\"chi\":{},\"n_eigen\":{},\"match\":{}}}",
                ea.ell,
                ea.legendre_disc,
                ea.eigenfactors.len(),
                ea.criterion_matches
            ));
            ea_list.push(ea);
        }

        let trace_mod_str: Vec<String> = sr
            .trace_mod
            .iter()
            .map(|&(ell, t)| format!("[{ell},{t}]"))
            .collect();

        p1a_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order_n\":{},\"trace_exact\":{},\"trace_schoof\":{},\"order_schoof\":{},\"exact_match\":{},\"trace_mod\":[{}],\"elkies_atkin\":[{}],\"schoof_fmul\":{},\"schoof_finv\":{},\"schoof_ops30\":{},\"schoof_wall_ms\":{:.4}}}",
            idx,
            inst.bits,
            inst.curve.p,
            inst.curve.a,
            inst.curve.b,
            inst.order_n,
            inst.trace_exact,
            sr.trace_crt,
            sr.order_schoof,
            exact_match,
            trace_mod_str.join(","),
            ea_labels.join(","),
            sr.fmul,
            sr.finv,
            sr.ops30,
            med_ms
        ));

        curve_divs.push(div);
        curve_maps.push(maps);
        curve_ea.push(ea_list);
    }

    // =========================================================================
    // PANEL 1B: Composite ell | #E Pohlig-Hellman & ell-Division Root Detector
    // =========================================================================
    let mut rng_p1b_c = SplitMix64::new(cfg.stream_p1b_curves);
    let mut rng_p1b_t = SplitMix64::new(cfg.stream_p1b_targets);
    let mut comp_curves = Vec::with_capacity(cfg.p1b_bits.len());
    for &bits in &cfg.p1b_bits {
        comp_curves.push(generate_composite_curve(
            bits,
            cfg.required_divisor,
            &mut rng_p1b_c,
        ));
    }

    let mut p1b_total = 0usize;
    let mut p1b_ph_verified = 0usize;
    let mut p1b_zero_targets = 0usize;
    let mut p1b_zero_exact_ell_roots = 0usize;
    let mut p1b_nonzero_targets = 0usize;
    let mut p1b_nonzero_exact_zero_roots = 0usize;
    let mut p1b_rows_json = Vec::new();

    for (idx, inst) in comp_curves.iter().enumerate() {
        let mut c = CostCounter::default();
        let div = DivPolys::build(&inst.curve, max_ell + 2, &mut c);
        let mut curve_ph_ok = 0usize;
        let mut curve_det_ok = 0usize;
        let mut curve_tests = 0usize;

        for &ell in &cfg.odd_torsion_primes {
            let map = div.mul_map(ell as usize, &mut c);
            let q_max = inst.order_n / ell;
            for t_idx in 0..cfg.p1b_targets_per_curve_per_ell {
                // Alternate k == 0 mod ell and k != 0 mod ell, ensuring y(Q) != 0
                let want_zero = t_idx % 2 == 0;
                let (k, q, xq) = loop {
                    let block = 1 + rng_p1b_t.gen_range(q_max - 1);
                    let rem = if want_zero {
                        0
                    } else {
                        1 + rng_p1b_t.gen_range(ell - 1)
                    };
                    let cand_k = (block * ell + rem) % inst.order_n;
                    if cand_k == 0 {
                        continue;
                    }
                    let pt = inst.curve.scalar_mul(inst.generator, cand_k, &mut c);
                    if let Point::Aff(x, y) = pt {
                        if y != 0 {
                            break (cand_k, pt, x);
                        }
                    }
                };

                let (r_rec, _) =
                    pohlig_hellman_mod_ell(&inst.curve, inst.generator, q, inst.order_n, ell);
                let ph_ok = r_rec == k % ell;
                let (root_cnt, _) = ell_division_fp_roots(&map, xq, inst.curve.p, &mut c);
                let det_ok = if want_zero {
                    p1b_zero_targets += 1;
                    if root_cnt == ell as usize {
                        p1b_zero_exact_ell_roots += 1;
                        true
                    } else {
                        false
                    }
                } else {
                    p1b_nonzero_targets += 1;
                    if root_cnt == 0 {
                        p1b_nonzero_exact_zero_roots += 1;
                        true
                    } else {
                        false
                    }
                };
                p1b_total += 1;
                curve_tests += 1;
                if ph_ok {
                    p1b_ph_verified += 1;
                    curve_ph_ok += 1;
                }
                if det_ok {
                    curve_det_ok += 1;
                }
            }
        }

        p1b_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order_n\":{},\"tests\":{},\"ph_verified\":{},\"detector_verified\":{}}}",
            idx,
            inst.bits,
            inst.curve.p,
            inst.curve.a,
            inst.curve.b,
            inst.order_n,
            curve_tests,
            curve_ph_ok,
            curve_det_ok
        ));
    }

    // =========================================================================
    // PANEL 2A: Prime-Order Unique ell-Division Preimage Rigidity
    // =========================================================================
    let mut rng_p2a = SplitMix64::new(cfg.stream_p2a_targets);
    let mut p2a_total = 0usize;
    let mut p2a_exact_one_root = 0usize;
    let mut p2a_exact_inv_match = 0usize;
    let mut p2a_by_ell: Vec<(u64, usize, usize, usize)> = Vec::new();

    for &ell in &cfg.torsion_primes {
        let mut ell_total = 0usize;
        let mut ell_one = 0usize;
        let mut ell_inv_ok = 0usize;
        for (c_idx, inst) in prime_curves.iter().enumerate() {
            let map = &curve_maps[c_idx][ell as usize];
            let ell_inv = inv_mod_general(ell, inst.order_n).unwrap();
            let mut c = CostCounter::default();
            for r in 0..ell {
                for _ in 0..cfg.p2a_targets_per_residue {
                    // Sample k in [1, N-1] with k % ell == r
                    let max_q = (inst.order_n - 1 - r) / ell;
                    let k = loop {
                        let q_val = rng_p2a.gen_range(max_q + 1);
                        let cand = q_val * ell + r;
                        if cand >= 1 && cand < inst.order_n {
                            break cand;
                        }
                    };
                    let q_pt = inst.curve.scalar_mul(inst.generator, k, &mut c);
                    let xq = match q_pt {
                        Point::Aff(x, _) => x,
                        Point::Inf => unreachable!(),
                    };
                    let (root_cnt, root_opt) =
                        ell_division_fp_roots(map, xq, inst.curve.p, &mut c);
                    let expected_pt = inst.curve.scalar_mul(q_pt, ell_inv, &mut c);
                    let expected_x = match expected_pt {
                        Point::Aff(x, _) => x,
                        Point::Inf => unreachable!(),
                    };
                    ell_total += 1;
                    p2a_total += 1;
                    if root_cnt == 1 {
                        ell_one += 1;
                        p2a_exact_one_root += 1;
                    }
                    if root_opt == Some(expected_x) {
                        ell_inv_ok += 1;
                        p2a_exact_inv_match += 1;
                    }
                }
            }
        }
        p2a_by_ell.push((ell, ell_total, ell_one, ell_inv_ok));
    }

    // =========================================================================
    // PANEL 2B: Elkies Eigenfactor & psi_ell Statistical Blindness (24,576 pts)
    // =========================================================================
    let mut rng_p2b = SplitMix64::new(cfg.stream_p2b_points);
    let n_primes_all = cfg.torsion_primes.len();
    let total_pts = prime_curves.len() * cfg.p2b_points_per_curve;

    // 6 observables:
    // 0: psi_legendre
    // 1: psi_lsb
    // 2: elkies_f_legendre
    // 3: elkies_f_lsb
    // 4: mul_diff_legendre
    // 5: mul_diff_lsb
    let obs_names = [
        "psi_legendre",
        "psi_lsb",
        "elkies_f_legendre",
        "elkies_f_lsb",
        "mul_diff_legendre",
        "mul_diff_lsb",
    ];

    let mut res_by_ell: Vec<Vec<u64>> = (0..n_primes_all)
        .map(|_| Vec::with_capacity(total_pts))
        .collect();
    let mut bin_by_obs_ell: Vec<Vec<Vec<u8>>> = (0..6)
        .map(|_| {
            (0..n_primes_all)
                .map(|_| Vec::with_capacity(total_pts))
                .collect()
        })
        .collect();
    let mut raw_by_obs_ell: Vec<Vec<Vec<u64>>> = (0..6)
        .map(|_| {
            (0..n_primes_all)
                .map(|_| Vec::with_capacity(total_pts))
                .collect()
        })
        .collect();

    // Elkies-only subset (chi in {0, +1}) for odd ell
    let mut elkies_only_res: Vec<Vec<u64>> = (0..cfg.odd_torsion_primes.len())
        .map(|_| Vec::new())
        .collect();
    let mut elkies_only_bin_leg: Vec<Vec<u8>> = (0..cfg.odd_torsion_primes.len())
        .map(|_| Vec::new())
        .collect();
    let mut elkies_only_bin_lsb: Vec<Vec<u8>> = (0..cfg.odd_torsion_primes.len())
        .map(|_| Vec::new())
        .collect();
    let mut elkies_only_raw: Vec<Vec<u64>> = (0..cfg.odd_torsion_primes.len())
        .map(|_| Vec::new())
        .collect();

    let mut c_p2b = CostCounter::default();
    for (c_idx, inst) in prime_curves.iter().enumerate() {
        let p = inst.curve.p;
        let div = &curve_divs[c_idx];
        let ea_list = &curve_ea[c_idx];
        for _ in 0..cfg.p2b_points_per_curve {
            let k = 1 + rng_p2b.gen_range(inst.order_n - 1);
            let q = inst.curve.scalar_mul(inst.generator, k, &mut c_p2b);
            let (xq, yq) = match q {
                Point::Aff(x, y) => (x, y),
                Point::Inf => unreachable!(),
            };

            for (e_idx, &ell) in cfg.torsion_primes.iter().enumerate() {
                let r = k % ell;
                res_by_ell[e_idx].push(r);

                let psi_val = if ell == 2 {
                    (2 * yq) % p
                } else {
                    div.psi_tilde[ell as usize].eval_scalar_raw(xq, p)
                };
                let f_val = if ell == 2 {
                    // Use phi_2(x) for ell=2 factor slot
                    curve_maps[c_idx][2].nx.eval_scalar_raw(xq, p)
                } else {
                    ea_list[e_idx - 1].eval_factor.eval_scalar_raw(xq, p)
                };
                let lq = inst.curve.scalar_mul(q, ell, &mut c_p2b);
                let xlq = match lq {
                    Point::Aff(x, _) => x,
                    Point::Inf => unreachable!(),
                };
                let diff_val = sub_mod(xlq, xq, p);

                let psi_leg = u8::from(legendre_raw(psi_val, p) == 1);
                let psi_lsb = (psi_val & 1) as u8;
                let f_leg = u8::from(legendre_raw(f_val, p) == 1);
                let f_lsb = (f_val & 1) as u8;
                let d_leg = u8::from(legendre_raw(diff_val, p) == 1);
                let d_lsb = (diff_val & 1) as u8;

                let bins = [psi_leg, psi_lsb, f_leg, f_lsb, d_leg, d_lsb];
                let raws = [psi_val, psi_val, f_val, f_val, diff_val, diff_val];
                for o in 0..6 {
                    bin_by_obs_ell[o][e_idx].push(bins[o]);
                    raw_by_obs_ell[o][e_idx].push(raws[o]);
                }

                if ell > 2 && ea_list[e_idx - 1].legendre_disc >= 0 {
                    let oe = e_idx - 1;
                    elkies_only_res[oe].push(r);
                    elkies_only_bin_leg[oe].push(f_leg);
                    elkies_only_bin_lsb[oe].push(f_lsb);
                    elkies_only_raw[oe].push(f_val);
                }
            }
        }
    }

    let mut p2b_cells_json = Vec::new();
    let mut all_mi = Vec::new();
    let mut all_abs_z_prop = Vec::new();
    let mut all_abs_z_chi2 = Vec::new();
    let mut all_abs_auc_dev = Vec::new();
    let mut obs_summary_json = Vec::new();

    for (o_idx, &obs_name) in obs_names.iter().enumerate() {
        let mut obs_mis = Vec::new();
        let mut obs_zs = Vec::new();
        let mut obs_aucs = Vec::new();
        for (e_idx, &ell) in cfg.torsion_primes.iter().enumerate() {
            let st = compute_blindness_stats(
                ell,
                &res_by_ell[e_idx],
                &bin_by_obs_ell[o_idx][e_idx],
                &raw_by_obs_ell[o_idx][e_idx],
            );
            all_mi.push(st.mi_bits);
            all_abs_z_prop.push(st.z_zero_vs_nonzero.abs());
            all_abs_z_chi2.push(st.z_chi2.abs());
            all_abs_auc_dev.push((st.auc_raw_zero_vs_nonzero - 0.5).abs());
            obs_mis.push(st.mi_bits);
            obs_zs.push(st.z_zero_vs_nonzero.abs());
            obs_aucs.push(st.auc_raw_zero_vs_nonzero);

            p2b_cells_json.push(format!(
                "{{\"observable\":\"{}\",\"ell\":{},\"n\":{},\"mi_bits\":{:.6},\"chi2\":{:.4},\"df\":{},\"z_chi2\":{:.4},\"z_prop\":{:.4},\"auc\":{:.5},\"p0\":{:.5},\"p1\":{:.5}}}",
                obs_name,
                ell,
                st.n,
                st.mi_bits,
                st.chi2,
                st.chi2_df,
                st.z_chi2,
                st.z_zero_vs_nonzero,
                st.auc_raw_zero_vs_nonzero,
                st.p_zero_class,
                st.p_nonzero_class
            ));
        }
        let mean_mi = obs_mis.iter().sum::<f64>() / obs_mis.len() as f64;
        let max_z = obs_zs.iter().cloned().fold(0.0f64, f64::max);
        let mean_auc = obs_aucs.iter().sum::<f64>() / obs_aucs.len() as f64;
        obs_summary_json.push(format!(
            "{{\"observable\":\"{}\",\"mean_mi_bits\":{:.6},\"max_abs_z_prop\":{:.4},\"mean_auc\":{:.5}}}",
            obs_name, mean_mi, max_z, mean_auc
        ));
    }

    let mut elkies_only_json = Vec::new();
    let mut elkies_only_max_z = 0.0f64;
    let mut elkies_only_max_mi = 0.0f64;
    let mut elkies_only_max_auc_dev = 0.0f64;
    for (oe, &ell) in cfg.odd_torsion_primes.iter().enumerate() {
        let st_leg = compute_blindness_stats(
            ell,
            &elkies_only_res[oe],
            &elkies_only_bin_leg[oe],
            &elkies_only_raw[oe],
        );
        let st_lsb = compute_blindness_stats(
            ell,
            &elkies_only_res[oe],
            &elkies_only_bin_lsb[oe],
            &elkies_only_raw[oe],
        );
        elkies_only_max_z = elkies_only_max_z
            .max(st_leg.z_zero_vs_nonzero.abs())
            .max(st_lsb.z_zero_vs_nonzero.abs());
        elkies_only_max_mi = elkies_only_max_mi.max(st_leg.mi_bits).max(st_lsb.mi_bits);
        elkies_only_max_auc_dev = elkies_only_max_auc_dev
            .max((st_leg.auc_raw_zero_vs_nonzero - 0.5).abs());
        elkies_only_json.push(format!(
            "{{\"ell\":{},\"n_elkies_pts\":{},\"leg_mi_bits\":{:.6},\"leg_z_prop\":{:.4},\"leg_chi2\":{:.4},\"lsb_mi_bits\":{:.6},\"lsb_z_prop\":{:.4},\"raw_auc\":{:.5}}}",
            ell,
            st_leg.n,
            st_leg.mi_bits,
            st_leg.z_zero_vs_nonzero,
            st_leg.chi2,
            st_lsb.mi_bits,
            st_lsb.z_zero_vs_nonzero,
            st_leg.auc_raw_zero_vs_nonzero
        ));
    }

    let p2b_mean_mi = all_mi.iter().sum::<f64>() / all_mi.len() as f64;
    let p2b_max_mi = all_mi.iter().cloned().fold(0.0f64, f64::max);
    let p2b_max_z_prop = all_abs_z_prop.iter().cloned().fold(0.0f64, f64::max);
    let p2b_max_z_chi2 = all_abs_z_chi2.iter().cloned().fold(0.0f64, f64::max);
    let p2b_max_auc_dev = all_abs_auc_dev.iter().cloned().fold(0.0f64, f64::max);

    // =========================================================================
    // PANEL 3: Polylog Schoof Point-Counting vs Omega(sqrt(N)) Cold Pollard Rho
    // =========================================================================
    let mut rng_p3_t = SplitMix64::new(cfg.stream_p3_targets);
    let mut rng_p3_w = SplitMix64::new(cfg.stream_p3_walks);

    let mut p3_rows_json = Vec::new();
    let mut rho_total_solves = 0usize;
    let mut rho_verified_solves = 0usize;
    let mut max_rho_ram = 0usize;

    let mut xs_log2_n = Vec::with_capacity(prime_curves.len());
    let mut ys_schoof_ops = Vec::with_capacity(prime_curves.len());
    let mut ys_schoof_fmul = Vec::with_capacity(prime_curves.len());
    let mut ys_schoof_wall = Vec::with_capacity(prime_curves.len());
    let mut ys_rho_ops = Vec::with_capacity(prime_curves.len());
    let mut ys_rho_fmul = Vec::with_capacity(prime_curves.len());
    let mut ys_rho_wall = Vec::with_capacity(prime_curves.len());

    let mut c_p3 = CostCounter::default();
    for (idx, inst) in prime_curves.iter().enumerate() {
        let n_targets = if idx < cfg.rho_high_start_index {
            cfg.rho_targets_low
        } else {
            cfg.rho_targets_high
        };
        let mut sum_ops = 0.0;
        let mut sum_fmul = 0.0;
        let mut sum_wall = 0.0;
        let mut sum_steps = 0.0;
        let mut cur_ver = 0usize;
        for _ in 0..n_targets {
            let k_secret = 2 + rng_p3_t.gen_range(inst.order_n - 3);
            let q = inst.curve.scalar_mul(inst.generator, k_secret, &mut c_p3);
            let rr = pollard_rho_w16(&inst.curve, inst.generator, q, inst.order_n, &mut rng_p3_w);
            rho_total_solves += 1;
            if rr.verified && rr.k_rec == k_secret {
                rho_verified_solves += 1;
                cur_ver += 1;
            }
            max_rho_ram = max_rho_ram.max(rr.peak_bytes);
            sum_ops += rr.ops30 as f64;
            sum_fmul += rr.fmul as f64;
            sum_wall += rr.wall_ms;
            sum_steps += rr.steps as f64;
        }
        let mean_rho_ops = sum_ops / n_targets as f64;
        let mean_rho_fmul = sum_fmul / n_targets as f64;
        let mean_rho_wall = sum_wall / n_targets as f64;
        let mean_rho_steps = sum_steps / n_targets as f64;

        xs_log2_n.push((inst.order_n as f64).log2());
        ys_schoof_ops.push((schoof_ops30[idx] as f64).log2());
        ys_schoof_fmul.push((schoof_fmul[idx] as f64).log2());
        ys_schoof_wall.push(schoof_timings_ms[idx].max(1e-6).log2());
        ys_rho_ops.push(mean_rho_ops.log2());
        ys_rho_fmul.push(mean_rho_fmul.log2());
        ys_rho_wall.push(mean_rho_wall.max(1e-6).log2());

        p3_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"order_n\":{},\"schoof_fmul\":{},\"schoof_finv\":{},\"schoof_ops30\":{},\"schoof_wall_ms\":{:.4},\"rho_targets\":{},\"rho_verified\":{},\"rho_mean_steps\":{:.2},\"rho_mean_fmul\":{:.2},\"rho_mean_ops30\":{:.2},\"rho_mean_wall_ms\":{:.4}}}",
            idx,
            inst.bits,
            inst.order_n,
            schoof_fmul[idx],
            schoof_finv[idx],
            schoof_ops30[idx],
            schoof_timings_ms[idx],
            n_targets,
            cur_ver,
            mean_rho_steps,
            mean_rho_fmul,
            mean_rho_ops,
            mean_rho_wall
        ));
    }

    let ols_schoof_ops = ols_log2_fit(&xs_log2_n, &ys_schoof_ops);
    let ols_schoof_fmul = ols_log2_fit(&xs_log2_n, &ys_schoof_fmul);
    let ols_schoof_wall = ols_log2_fit(&xs_log2_n, &ys_schoof_wall);
    let ols_rho_ops = ols_log2_fit(&xs_log2_n, &ys_rho_ops);
    let ols_rho_fmul = ols_log2_fit(&xs_log2_n, &ys_rho_fmul);
    let ols_rho_wall = ols_log2_fit(&xs_log2_n, &ys_rho_wall);

    let slope_gap_sigma = (ols_rho_ops.slope - ols_schoof_ops.slope)
        / (ols_rho_ops.se_slope.powi(2) + ols_schoof_ops.se_slope.powi(2)).sqrt();
    let crossover_bits =
        (ols_schoof_ops.intercept - ols_rho_ops.intercept) / (ols_rho_ops.slope - ols_schoof_ops.slope);

    let total_wall_s = t_total.elapsed().as_secs_f64();

    let p2a_by_ell_json: Vec<String> = p2a_by_ell
        .iter()
        .map(|&(ell, tot, one, inv_ok)| {
            format!(
                "{{\"ell\":{},\"targets\":{},\"exact_one_root\":{},\"exact_inv_match\":{}}}",
                ell, tot, one, inv_ok
            )
        })
        .collect();

    let fmt_ols = |f: &prime_schoof_elkies_asym::OlsFit| {
        format!(
            "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6},\"n\":{}}}",
            f.slope, f.intercept, f.r2, f.se_slope, f.ci95_lo, f.ci95_hi, f.n
        )
    };

    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-SCHOOF-ELKIES-TORSION-ASYMMETRY-20261225\",\n\
  \"expspec_id\": \"EXP-PSET-001\",\n\
  \"total_wall_s\": {:.4},\n\
  \"panel1a_summary\": {{\n\
    \"total_curves\": {},\n\
    \"schoof_order_verified\": {},\n\
    \"elkies_atkin_pairs\": {},\n\
    \"elkies_atkin_matched\": {},\n\
    \"elkies_split_count\": {},\n\
    \"elkies_ramified_count\": {},\n\
    \"atkin_inert_count\": {}\n\
  }},\n\
  \"panel1a_rows\": [\n    {}\n  ],\n\
  \"panel1b_summary\": {{\n\
    \"total_curves\": {},\n\
    \"required_divisor\": {},\n\
    \"total_targets\": {},\n\
    \"ph_verified\": {},\n\
    \"zero_class_targets\": {},\n\
    \"zero_class_exact_ell_roots\": {},\n\
    \"nonzero_class_targets\": {},\n\
    \"nonzero_class_exact_zero_roots\": {}\n\
  }},\n\
  \"panel1b_rows\": [\n    {}\n  ],\n\
  \"panel2a_summary\": {{\n\
    \"total_targets\": {},\n\
    \"exact_one_root\": {},\n\
    \"exact_inv_match\": {},\n\
    \"by_ell\": [{}]\n\
  }},\n\
  \"panel2b_summary\": {{\n\
    \"total_curves\": {},\n\
    \"points_per_curve\": {},\n\
    \"total_points\": {},\n\
    \"num_observables\": 6,\n\
    \"num_cells\": {},\n\
    \"mean_mi_bits\": {:.6},\n\
    \"max_mi_bits\": {:.6},\n\
    \"max_abs_z_prop\": {:.4},\n\
    \"max_abs_z_chi2\": {:.4},\n\
    \"max_abs_auc_dev\": {:.5},\n\
    \"elkies_only_max_abs_z_prop\": {:.4},\n\
    \"elkies_only_max_mi_bits\": {:.6},\n\
    \"elkies_only_max_abs_auc_dev\": {:.5},\n\
    \"by_observable\": [{}],\n\
    \"elkies_only_by_ell\": [{}]\n\
  }},\n\
  \"panel2b_cells\": [\n    {}\n  ],\n\
  \"panel3_summary\": {{\n\
    \"total_curves\": {},\n\
    \"rho_total_solves\": {},\n\
    \"rho_verified_solves\": {},\n\
    \"max_rho_peak_bytes\": {},\n\
    \"ols_schoof_ops30\": {},\n\
    \"ols_schoof_fmul\": {},\n\
    \"ols_schoof_wall_ms\": {},\n\
    \"ols_rho_ops30\": {},\n\
    \"ols_rho_fmul\": {},\n\
    \"ols_rho_wall_ms\": {},\n\
    \"slope_gap_sigma\": {:.2},\n\
    \"projected_ops30_crossover_bits\": {:.2}\n\
  }},\n\
  \"panel3_rows\": [\n    {}\n  ]\n\
}}\n",
        total_wall_s,
        prime_curves.len(),
        p1a_order_exact,
        p1a_ea_total,
        p1a_ea_matched,
        p1a_elkies_split,
        p1a_elkies_ramified,
        p1a_atkin_inert,
        p1a_rows_json.join(",\n    "),
        comp_curves.len(),
        cfg.required_divisor,
        p1b_total,
        p1b_ph_verified,
        p1b_zero_targets,
        p1b_zero_exact_ell_roots,
        p1b_nonzero_targets,
        p1b_nonzero_exact_zero_roots,
        p1b_rows_json.join(",\n    "),
        p2a_total,
        p2a_exact_one_root,
        p2a_exact_inv_match,
        p2a_by_ell_json.join(", "),
        prime_curves.len(),
        cfg.p2b_points_per_curve,
        total_pts,
        p2b_cells_json.len(),
        p2b_mean_mi,
        p2b_max_mi,
        p2b_max_z_prop,
        p2b_max_z_chi2,
        p2b_max_auc_dev,
        elkies_only_max_z,
        elkies_only_max_mi,
        elkies_only_max_auc_dev,
        obs_summary_json.join(", "),
        elkies_only_json.join(", "),
        p2b_cells_json.join(",\n    "),
        prime_curves.len(),
        rho_total_solves,
        rho_verified_solves,
        max_rho_ram,
        fmt_ols(&ols_schoof_ops),
        fmt_ols(&ols_schoof_fmul),
        fmt_ols(&ols_schoof_wall),
        fmt_ols(&ols_rho_ops),
        fmt_ols(&ols_rho_fmul),
        fmt_ols(&ols_rho_wall),
        slope_gap_sigma,
        crossover_bits,
        p3_rows_json.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results JSON");

    println!(
        "Wave 68D complete in {:.3}s | P1A: {}/{} Schoof, {}/{} Elkies-Atkin | P1B: {}/{} PH, {}/{} zero-det, {}/{} nz-det | P2A: {}/{} unique-root ({}/{} inv-match) | P2B: {} pts, mean_MI={:.6}, max|Z|={:.3}, max|AUC-0.5|={:.4} | P3: {}/{} rho, Schoof_slope={:.4} vs Rho_slope={:.4} ({:.1} sigma)",
        total_wall_s,
        p1a_order_exact,
        prime_curves.len(),
        p1a_ea_matched,
        p1a_ea_total,
        p1b_ph_verified,
        p1b_total,
        p1b_zero_exact_ell_roots,
        p1b_zero_targets,
        p1b_nonzero_exact_zero_roots,
        p1b_nonzero_targets,
        p2a_exact_one_root,
        p2a_total,
        p2a_exact_inv_match,
        p2a_total,
        total_pts,
        p2b_mean_mi,
        p2b_max_z_prop,
        p2b_max_auc_dev,
        rho_verified_solves,
        rho_total_solves,
        ols_schoof_ops.slope,
        ols_rho_ops.slope,
        slope_gap_sigma
    );
}
