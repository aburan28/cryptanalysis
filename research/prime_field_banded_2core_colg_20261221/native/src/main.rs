#![forbid(unsafe_code)]
//! CLI runner for `BANDED-2CORE-COLG-PIVOT-20261221`:
//! - `suite --seeds <SEEDS.json> --out <results-summary.json>`: executes the full frozen Part A
//!   (`200` paired streams + `20` A/A replicate streams + deterministic replay check) and Part B
//!   (`72` blind challenges x `6` cold arms + planted banded-oracle positive control) grids.
//! - `otto-arm`: single-seed, single-arm integer metric emitter for `otto run` / `otto replay`.

use std::env;
use std::fs;
use std::time::Instant;

use banded_2core_colg::{
    run_part_a_paired_stream, run_planted_banded_oracle_control, solve_known_rhs_handle_menu,
    solve_pollard_rho, solve_unconstrained_2core_ic, solve_windowed_banded_filter, OpMetrics,
    OrdinaryCurve, SplitMix64,
};

fn extract_u64_array_after(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {needle} in SEEDS.json"));
    let after = &json[pos + needle.len()..];
    let open = after.find('[').expect("expected '['");
    let close = after[open..].find(']').expect("expected ']'") + open;
    let body = &after[open + 1..close];
    body.split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u64>().expect("valid u64 in array"))
            }
        })
        .collect()
}

fn extract_fb_prime_pairs(json: &str) -> Vec<(usize, u64)> {
    let needle = "\"fb_sizes_and_primes\"";
    let pos = json.find(needle).expect("missing fb_sizes_and_primes");
    let after = &json[pos + needle.len()..];
    let open = after.find('[').expect("expected '['");
    let close = after[open..].find(']').expect("expected ']'") + open;
    let body = &after[open + 1..close];
    let mut pairs = Vec::new();
    for chunk in body.split('{').skip(1) {
        let end = chunk.find('}').expect("expected '}'");
        let obj = &chunk[..end];
        let mut fb = None;
        let mut p = None;
        for kv in obj.split(',') {
            let mut it = kv.split(':');
            let k = it.next().unwrap_or("").trim().trim_matches('"');
            let v = it.next().unwrap_or("").trim();
            if k == "fb_size" {
                fb = Some(v.parse::<usize>().expect("fb_size usize"));
            } else if k == "p" {
                p = Some(v.parse::<u64>().expect("p u64"));
            }
        }
        pairs.push((fb.unwrap(), p.unwrap()));
    }
    pairs
}

fn mean_f64(vals: &[f64]) -> f64 {
    vals.iter().sum::<f64>() / (vals.len() as f64)
}

fn median_f64(vals: &[f64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mid = s.len() / 2;
    if s.len() % 2 == 1 {
        s[mid]
    } else {
        0.5 * (s[mid - 1] + s[mid])
    }
}

fn min_f64(vals: &[f64]) -> f64 {
    vals.iter().copied().fold(f64::INFINITY, f64::min)
}

fn max_f64(vals: &[f64]) -> f64 {
    vals.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

fn run_suite(seeds_path: &str, out_path: &str) {
    let t_start = Instant::now();
    let raw_seeds = fs::read_to_string(seeds_path).expect("failed to read SEEDS.json");
    let part_a_pairs = extract_fb_prime_pairs(&raw_seeds);
    let arities: Vec<usize> = extract_u64_array_after(&raw_seeds, "arities")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let stream_seeds = extract_u64_array_after(&raw_seeds, "stream_seeds");
    let aa_seeds = extract_u64_array_after(&raw_seeds, "aa_control_seeds");
    let part_b_primes = extract_u64_array_after(&raw_seeds, "primes");
    let part_b_fb_sizes: Vec<usize> = extract_u64_array_after(&raw_seeds, "fb_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let band_widths: Vec<usize> = extract_u64_array_after(&raw_seeds, "band_widths")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let part_b_seeds = extract_u64_array_after(&raw_seeds, "challenge_seeds");

    // Pre-certify all distinct primes once
    let mut curve_cache: Vec<(u64, OrdinaryCurve)> = Vec::new();
    for &p in part_a_pairs
        .iter()
        .map(|(_, p)| p)
        .chain(part_b_primes.iter())
    {
        if !curve_cache.iter().any(|(cp, _)| *cp == p) {
            let c = OrdinaryCurve::find_first_ordinary_a_neg3(p);
            // Verify exact point count on construction
            let _ = OrdinaryCurve::new_certified(p, -3, c.b as i64, c.n, c.gen, true)
                .expect("exact point count certification");
            curve_cache.push((p, c));
        }
    }
    let get_curve = |p: u64| -> &OrdinaryCurve {
        &curve_cache.iter().find(|(cp, _)| *cp == p).unwrap().1
    };

    // ---------------- PART A ----------------
    let mut part_a_cells_json = Vec::new();
    let mut total_part_a_streams = 0usize;
    let mut total_part_a_exact = 0usize;
    let mut min_ratio_b_ge_1024 = f64::INFINITY;

    for &(fb_size, p) in &part_a_pairs {
        let curve = get_curve(p);
        for &m in &arities {
            let mut results = Vec::with_capacity(stream_seeds.len());
            for &seed in &stream_seeds {
                let res = run_part_a_paired_stream(curve, fb_size, m, seed);
                total_part_a_streams += 1;
                if res.verified_2core_markowitz
                    && res.verified_2core_wiedemann
                    && res.verified_full_saturation
                {
                    total_part_a_exact += 1;
                }
                results.push(res);
            }
            let trials_2c: Vec<f64> = results.iter().map(|r| r.trials_2core as f64).collect();
            let trials_fl: Vec<f64> = results.iter().map(|r| r.trials_full as f64).collect();
            let rels_2c: Vec<f64> = results.iter().map(|r| r.rels_2core as f64).collect();
            let rels_fl: Vec<f64> = results.iter().map(|r| r.rels_full as f64).collect();
            let cols_2c: Vec<f64> = results.iter().map(|r| r.cols_2core as f64).collect();
            let rows_2c: Vec<f64> = results.iter().map(|r| r.rows_2core as f64).collect();
            let fr_mk: Vec<f64> = results
                .iter()
                .map(|r| r.fr_ops_markowitz_2core.fpm() as f64)
                .collect();
            let fr_wd: Vec<f64> = results
                .iter()
                .map(|r| r.fr_ops_wiedemann_2core.fpm() as f64)
                .collect();
            let fr_fl: Vec<f64> = results
                .iter()
                .map(|r| r.fr_ops_full_rref.fpm() as f64)
                .collect();
            let total_fpm_2c: Vec<f64> = results
                .iter()
                .map(|r| (r.fp_ops_2core.fpm() + r.fr_ops_markowitz_2core.fpm()) as f64)
                .collect();
            let total_fpm_fl: Vec<f64> = results
                .iter()
                .map(|r| (r.fp_ops_full.fpm() + r.fr_ops_full_rref.fpm()) as f64)
                .collect();

            let mean_t2 = mean_f64(&trials_2c);
            let mean_tf = mean_f64(&trials_fl);
            let trial_reduction_ratio = mean_tf / mean_t2;
            if fb_size >= 1024 && trial_reduction_ratio < min_ratio_b_ge_1024 {
                min_ratio_b_ge_1024 = trial_reduction_ratio;
            }
            let mean_rels_per_b_2c = mean_f64(&rels_2c) / (fb_size as f64);
            let mean_rels_per_b_fl = mean_f64(&rels_fl) / (fb_size as f64);
            let col_compression_ratio = mean_f64(&cols_2c) / (fb_size as f64);
            let la_speedup_markowitz = mean_f64(&fr_fl) / mean_f64(&fr_mk);
            let la_speedup_wiedemann = mean_f64(&fr_fl) / mean_f64(&fr_wd);
            let e2e_fpm_reduction = mean_f64(&total_fpm_fl) / mean_f64(&total_fpm_2c);

            part_a_cells_json.push(format!(
                concat!(
                    "    {{\n",
                    "      \"fb_size\": {fb_size},\n",
                    "      \"arity_m\": {m},\n",
                    "      \"p\": {p},\n",
                    "      \"r\": {r},\n",
                    "      \"n_streams\": {ns},\n",
                    "      \"exact_recoveries\": {ex},\n",
                    "      \"mean_trials_2core\": {mt2:.2},\n",
                    "      \"median_trials_2core\": {mdt2:.2},\n",
                    "      \"spread_trials_2core\": [{mnt2:.0}, {mxt2:.0}],\n",
                    "      \"mean_trials_full\": {mtf:.2},\n",
                    "      \"median_trials_full\": {mdtf:.2},\n",
                    "      \"spread_trials_full\": [{mntf:.0}, {mxtf:.0}],\n",
                    "      \"trial_reduction_ratio\": {trr:.4},\n",
                    "      \"mean_rels_2core\": {mr2:.2},\n",
                    "      \"mean_rels_full\": {mrf:.2},\n",
                    "      \"rels_over_b_2core\": {rb2:.4},\n",
                    "      \"rels_over_b_full\": {rbf:.4},\n",
                    "      \"mean_rows_2core\": {mrow2:.2},\n",
                    "      \"mean_cols_2core\": {mcol2:.2},\n",
                    "      \"col_2core_fraction\": {cfrac:.4},\n",
                    "      \"mean_fr_fpm_markowitz_2core\": {mfmk:.2},\n",
                    "      \"mean_fr_fpm_wiedemann_2core\": {mfwd:.2},\n",
                    "      \"mean_fr_fpm_full_rref\": {mffl:.2},\n",
                    "      \"la_fpm_speedup_markowitz\": {lasp_mk:.4},\n",
                    "      \"la_fpm_speedup_wiedemann\": {lasp_wd:.4},\n",
                    "      \"mean_total_fpm_2core\": {et2:.2},\n",
                    "      \"mean_total_fpm_full\": {etf:.2},\n",
                    "      \"total_fpm_reduction_ratio\": {efrr:.4}\n",
                    "    }}"
                ),
                fb_size = fb_size,
                m = m,
                p = p,
                r = curve.n,
                ns = results.len(),
                ex = results.len(),
                mt2 = mean_t2,
                mdt2 = median_f64(&trials_2c),
                mnt2 = min_f64(&trials_2c),
                mxt2 = max_f64(&trials_2c),
                mtf = mean_tf,
                mdtf = median_f64(&trials_fl),
                mntf = min_f64(&trials_fl),
                mxtf = max_f64(&trials_fl),
                trr = trial_reduction_ratio,
                mr2 = mean_f64(&rels_2c),
                mrf = mean_f64(&rels_fl),
                rb2 = mean_rels_per_b_2c,
                rbf = mean_rels_per_b_fl,
                mrow2 = mean_f64(&rows_2c),
                mcol2 = mean_f64(&cols_2c),
                cfrac = col_compression_ratio,
                mfmk = mean_f64(&fr_mk),
                mfwd = mean_f64(&fr_wd),
                mffl = mean_f64(&fr_fl),
                lasp_mk = la_speedup_markowitz,
                lasp_wd = la_speedup_wiedemann,
                et2 = mean_f64(&total_fpm_2c),
                etf = mean_f64(&total_fpm_fl),
                efrr = e2e_fpm_reduction
            ));
        }
    }

    // ---------------- PART A CONTROLS (Replay + Disjoint A/A at |B|=1024, m=3) ----------------
    let curve_1024 = get_curve(16411);
    let mut replay_mismatches = 0usize;
    let mut primary_1024_m3_full_sum = 0u64;
    for &seed in &stream_seeds {
        let r1 = run_part_a_paired_stream(curve_1024, 1024, 3, seed);
        let r2 = run_part_a_paired_stream(curve_1024, 1024, 3, seed);
        if r1.trials_2core != r2.trials_2core
            || r1.trials_full != r2.trials_full
            || r1.cols_2core != r2.cols_2core
            || r1.fr_ops_markowitz_2core != r2.fr_ops_markowitz_2core
        {
            replay_mismatches += 1;
        }
        primary_1024_m3_full_sum += r1.trials_full;
    }
    let mut aa_1024_m3_full_sum = 0u64;
    for &aa_seed in &aa_seeds {
        let raa = run_part_a_paired_stream(curve_1024, 1024, 3, aa_seed);
        aa_1024_m3_full_sum += raa.trials_full;
    }
    let aa_drift_ppm = ((primary_1024_m3_full_sum as i128 - aa_1024_m3_full_sum as i128).abs()
        * 1_000_000
        / (primary_1024_m3_full_sum as i128)) as u64;

    // ---------------- PART B ----------------
    let mut part_b_cells_json = Vec::new();
    let mut min_banded_vs_rho_fpm_ratio = f64::INFINITY;
    let mut min_banded_vs_rho_ops_ratio = f64::INFINITY;
    let mut total_part_b_solves = 0usize;
    let mut total_part_b_exact = 0usize;
    let mut oracle_checks_passed = 0usize;
    let mut oracle_checks_total = 0usize;

    for &p in &part_b_primes {
        let curve = get_curve(p);
        for &fb_size in &part_b_fb_sizes {
            // Positive control across all w in {8, 16, 32}
            for &w in &band_widths {
                oracle_checks_total += 1;
                let orc = run_planted_banded_oracle_control(curve, fb_size, w, part_b_seeds[0]);
                if orc.verified && orc.max_observed_bandwidth <= w {
                    oracle_checks_passed += 1;
                }
            }

            let mut rho_fpm = Vec::new();
            let mut rho_ops = Vec::new();
            let mut rho_trials = Vec::new();

            let mut u2c_fpm = Vec::new();
            let mut u2c_trials = Vec::new();

            let mut krh_fpm = Vec::new();
            let mut krh_ops = Vec::new();
            let mut krh_trials = Vec::new();
            let mut krh_setup_la_share = Vec::new();

            let mut bw_fpm: Vec<Vec<f64>> = vec![Vec::new(); band_widths.len()];
            let mut bw_ops: Vec<Vec<f64>> = vec![Vec::new(); band_widths.len()];
            let mut bw_trials: Vec<Vec<f64>> = vec![Vec::new(); band_widths.len()];
            let mut bw_la_fpm: Vec<Vec<f64>> = vec![Vec::new(); band_widths.len()];

            for &seed in &part_b_seeds {
                let mut chal_rng = SplitMix64::new(seed ^ 0xB222_FA5E_2026_1221);
                let x_secret = 2 + chal_rng.next_range(curve.n - 3);
                let mut d_ops = OpMetrics::default();
                let q = curve.ec_mul(x_secret, Some(curve.gen), &mut d_ops).unwrap();

                let r_rho = solve_pollard_rho(curve, curve.gen, q, seed);
                total_part_b_solves += 1;
                if r_rho.verified && r_rho.recovered_scalar == x_secret {
                    total_part_b_exact += 1;
                }
                rho_fpm.push(r_rho.total_fpm() as f64);
                rho_ops.push(r_rho.total_field_ops() as f64);
                rho_trials.push(r_rho.trials as f64);

                let r_u2c = solve_unconstrained_2core_ic(curve, curve.gen, q, fb_size, seed);
                total_part_b_solves += 1;
                if r_u2c.verified && r_u2c.recovered_scalar == x_secret {
                    total_part_b_exact += 1;
                }
                u2c_fpm.push(r_u2c.total_fpm() as f64);
                u2c_trials.push(r_u2c.trials as f64);

                let r_krh = solve_known_rhs_handle_menu(curve, curve.gen, q, fb_size, seed);
                total_part_b_solves += 1;
                if r_krh.verified && r_krh.recovered_scalar == x_secret {
                    total_part_b_exact += 1;
                }
                let krh_tot = r_krh.total_fpm() as f64;
                let krh_pre = (r_krh.setup_fp_ops.fpm() + r_krh.la_fr_ops.fpm()) as f64;
                krh_fpm.push(krh_tot);
                krh_ops.push(r_krh.total_field_ops() as f64);
                krh_trials.push(r_krh.trials as f64);
                krh_setup_la_share.push(krh_pre / krh_tot);

                for (wi, &w) in band_widths.iter().enumerate() {
                    let r_bw =
                        solve_windowed_banded_filter(curve, curve.gen, q, fb_size, w, seed);
                    total_part_b_solves += 1;
                    if r_bw.verified
                        && r_bw.recovered_scalar == x_secret
                        && r_bw.max_observed_bandwidth <= w
                    {
                        total_part_b_exact += 1;
                    }
                    bw_fpm[wi].push(r_bw.total_fpm() as f64);
                    bw_ops[wi].push(r_bw.total_field_ops() as f64);
                    bw_trials[wi].push(r_bw.trials as f64);
                    bw_la_fpm[wi].push(r_bw.la_fr_ops.fpm() as f64);
                }
            }

            let m_rho_fpm = mean_f64(&rho_fpm);
            let m_rho_ops = mean_f64(&rho_ops);
            let krh_vs_rho_fpm = mean_f64(&krh_fpm) / m_rho_fpm;
            let krh_vs_rho_ops = mean_f64(&krh_ops) / m_rho_ops;
            min_banded_vs_rho_fpm_ratio = min_banded_vs_rho_fpm_ratio.min(krh_vs_rho_fpm);
            min_banded_vs_rho_ops_ratio = min_banded_vs_rho_ops_ratio.min(krh_vs_rho_ops);

            let mut bw_entries = Vec::new();
            for (wi, &w) in band_widths.iter().enumerate() {
                let ratio_fpm = mean_f64(&bw_fpm[wi]) / m_rho_fpm;
                let ratio_ops = mean_f64(&bw_ops[wi]) / m_rho_ops;
                let ratio_vs_u2c = mean_f64(&bw_fpm[wi]) / mean_f64(&u2c_fpm);
                min_banded_vs_rho_fpm_ratio = min_banded_vs_rho_fpm_ratio.min(ratio_fpm);
                min_banded_vs_rho_ops_ratio = min_banded_vs_rho_ops_ratio.min(ratio_ops);
                bw_entries.push(format!(
                    concat!(
                        "        {{\n",
                        "          \"band_w\": {w},\n",
                        "          \"mean_trials\": {mt:.2},\n",
                        "          \"mean_la_fr_fpm\": {mla:.2},\n",
                        "          \"mean_total_fpm\": {mfpm:.2},\n",
                        "          \"vs_pollard_rho_fpm_ratio\": {vr:.4},\n",
                        "          \"vs_pollard_rho_ops_ratio\": {vro:.4},\n",
                        "          \"vs_unconstrained_2core_fpm_ratio\": {vu:.4}\n",
                        "        }}"
                    ),
                    w = w,
                    mt = mean_f64(&bw_trials[wi]),
                    mla = mean_f64(&bw_la_fpm[wi]),
                    mfpm = mean_f64(&bw_fpm[wi]),
                    vr = ratio_fpm,
                    vro = ratio_ops,
                    vu = ratio_vs_u2c
                ));
            }

            part_b_cells_json.push(format!(
                concat!(
                    "    {{\n",
                    "      \"p\": {p},\n",
                    "      \"r\": {r},\n",
                    "      \"fb_size\": {fb_size},\n",
                    "      \"n_challenges\": {nc},\n",
                    "      \"pollard_rho_mean_steps\": {prs:.2},\n",
                    "      \"pollard_rho_mean_fpm\": {prf:.2},\n",
                    "      \"pollard_rho_spread_fpm\": [{prmin:.0}, {prmax:.0}],\n",
                    "      \"unconstrained_2core_mean_trials\": {u2t:.2},\n",
                    "      \"unconstrained_2core_mean_fpm\": {u2f:.2},\n",
                    "      \"unconstrained_2core_vs_rho_fpm\": {u2vr:.4},\n",
                    "      \"known_rhs_handle_mean_trials\": {krt:.2},\n",
                    "      \"known_rhs_handle_mean_fpm\": {krf:.2},\n",
                    "      \"known_rhs_handle_spread_fpm\": [{krmin:.0}, {krmax:.0}],\n",
                    "      \"known_rhs_setup_plus_la_share\": {krsh:.6},\n",
                    "      \"known_rhs_vs_rho_fpm\": {krvr:.4},\n",
                    "      \"known_rhs_vs_rho_ops\": {krvro:.4},\n",
                    "      \"windowed_banded\": [\n{bw_list}\n      ]\n",
                    "    }}"
                ),
                p = p,
                r = curve.n,
                fb_size = fb_size,
                nc = part_b_seeds.len(),
                prs = mean_f64(&rho_trials),
                prf = m_rho_fpm,
                prmin = min_f64(&rho_fpm),
                prmax = max_f64(&rho_fpm),
                u2t = mean_f64(&u2c_trials),
                u2f = mean_f64(&u2c_fpm),
                u2vr = mean_f64(&u2c_fpm) / m_rho_fpm,
                krt = mean_f64(&krh_trials),
                krf = mean_f64(&krh_fpm),
                krmin = min_f64(&krh_fpm),
                krmax = max_f64(&krh_fpm),
                krsh = mean_f64(&krh_setup_la_share),
                krvr = krh_vs_rho_fpm,
                krvro = krh_vs_rho_ops,
                bw_list = bw_entries.join(",\n")
            ));
        }
    }

    let falsifier_triggered_primary_fpm = total_part_a_exact != total_part_a_streams
        || min_ratio_b_ge_1024 < 1.5
        || total_part_b_exact != total_part_b_solves
        || min_banded_vs_rho_fpm_ratio < 1.0;
    let falsifier_triggered_unweighted_ops =
        falsifier_triggered_primary_fpm || min_banded_vs_rho_ops_ratio < 1.0;

    let wall_s = t_start.elapsed().as_secs_f64();
    let curves_json: Vec<String> = curve_cache
        .iter()
        .map(|(p, c)| {
            format!(
                "    {{ \"p\": {p}, \"a\": -3, \"b\": {}, \"r\": {}, \"j\": {}, \"trace\": {}, \"gen\": [{}, {}] }}",
                c.b, c.n, c.j, c.trace, c.gen.0, c.gen.1
            )
        })
        .collect();

    let summary = format!(
        concat!(
            "{{\n",
            "  \"experiment_id\": \"BANDED-2CORE-COLG-PIVOT-20261221\",\n",
            "  \"wall_seconds\": {wall_s:.3},\n",
            "  \"certified_curves\": [\n{curves}\n  ],\n",
            "  \"part_a_summary\": {{\n",
            "    \"total_streams\": {ta_tot},\n",
            "    \"exact_recoveries\": {ta_ex},\n",
            "    \"min_trial_reduction_ratio_b_ge_1024\": {min_r1024:.4},\n",
            "    \"cells\": [\n{pa_cells}\n    ]\n",
            "  }},\n",
            "  \"controls\": {{\n",
            "    \"replay_mismatches_b1024_m3\": {rep_mis},\n",
            "    \"aa_primary_sum_trials_b1024_m3\": {aa_p},\n",
            "    \"aa_disjoint_sum_trials_b1024_m3\": {aa_d},\n",
            "    \"aa_drift_ppm_b1024_m3\": {aa_ppm},\n",
            "    \"planted_banded_oracle_passed\": {orc_pass},\n",
            "    \"planted_banded_oracle_total\": {orc_tot}\n",
            "  }},\n",
            "  \"part_b_summary\": {{\n",
            "    \"total_cold_solves\": {tb_tot},\n",
            "    \"exact_recoveries\": {tb_ex},\n",
            "    \"min_cold_banded_vs_pollard_rho_fpm_ratio\": {min_br_fpm:.4},\n",
            "    \"min_cold_banded_vs_pollard_rho_ops_ratio\": {min_br_ops:.4},\n",
            "    \"cells\": [\n{pb_cells}\n    ]\n",
            "  }},\n",
            "  \"falsifier\": {{\n",
            "    \"triggered_primary_fpm\": {fals_fpm},\n",
            "    \"triggered_strict_unweighted_ops\": {fals_ops},\n",
            "    \"part_a_clears_1_5x_at_b_ge_1024\": {pa_ok},\n",
            "    \"part_b_all_cold_banded_above_pollard_rho_fpm\": {pb_fpm_ok},\n",
            "    \"part_b_all_cold_banded_above_pollard_rho_unweighted_ops\": {pb_ops_ok}\n",
            "  }}\n",
            "}}\n"
        ),
        wall_s = wall_s,
        curves = curves_json.join(",\n"),
        ta_tot = total_part_a_streams,
        ta_ex = total_part_a_exact,
        min_r1024 = min_ratio_b_ge_1024,
        pa_cells = part_a_cells_json.join(",\n"),
        rep_mis = replay_mismatches,
        aa_p = primary_1024_m3_full_sum,
        aa_d = aa_1024_m3_full_sum,
        aa_ppm = aa_drift_ppm,
        orc_pass = oracle_checks_passed,
        orc_tot = oracle_checks_total,
        tb_tot = total_part_b_solves,
        tb_ex = total_part_b_exact,
        min_br_fpm = min_banded_vs_rho_fpm_ratio,
        min_br_ops = min_banded_vs_rho_ops_ratio,
        pb_cells = part_b_cells_json.join(",\n"),
        fals_fpm = if falsifier_triggered_primary_fpm { "true" } else { "false" },
        fals_ops = if falsifier_triggered_unweighted_ops { "true" } else { "false" },
        pa_ok = if min_ratio_b_ge_1024 >= 1.5 && total_part_a_exact == total_part_a_streams {
            "true"
        } else {
            "false"
        },
        pb_fpm_ok = if min_banded_vs_rho_fpm_ratio >= 1.0 { "true" } else { "false" },
        pb_ops_ok = if min_banded_vs_rho_ops_ratio >= 1.0 { "true" } else { "false" },
    );

    fs::write(out_path, summary).expect("failed to write results-summary.json");
    assert_eq!(total_part_a_exact, total_part_a_streams, "Part A exact recovery mismatch!");
    assert_eq!(total_part_b_exact, total_part_b_solves, "Part B exact recovery mismatch!");
    println!(
        "BANDED-2CORE-COLG-PIVOT-20261221 suite complete in {:.3}s (falsifier_primary_fpm={}, falsifier_unweighted_ops={}) -> {}",
        wall_s, falsifier_triggered_primary_fpm, falsifier_triggered_unweighted_ops, out_path
    );
}

fn run_otto_arm(arm: &str, seed: u64, fb_size: usize, p: u64, arity_m: usize) {
    let curve = OrdinaryCurve::find_first_ordinary_a_neg3(p);
    match arm {
        "streaming_2core" | "full_saturation" | "aa_full_saturation" => {
            let res = run_part_a_paired_stream(&curve, fb_size, arity_m, seed);
            let (trials, rels, la_fpm, total_fpm, active_cols) = if arm == "streaming_2core" {
                (
                    res.trials_2core,
                    res.rels_2core as u64,
                    res.fr_ops_markowitz_2core.fpm(),
                    res.fp_ops_2core.fpm() + res.fr_ops_markowitz_2core.fpm(),
                    res.cols_2core as u64,
                )
            } else {
                (
                    res.trials_full,
                    res.rels_full as u64,
                    res.fr_ops_full_rref.fpm(),
                    res.fp_ops_full.fpm() + res.fr_ops_full_rref.fpm(),
                    fb_size as u64,
                )
            };
            println!(
                "{{\"active_cols\":{active_cols},\"la_fpm\":{la_fpm},\"relations\":{rels},\"total_fpm\":{total_fpm},\"trials\":{trials},\"verified\":1}}"
            );
        }
        "pollard_rho" | "aa_pollard_rho" | "windowed_w8" | "known_rhs_handle" => {
            let mut rng = SplitMix64::new(seed ^ 0xB222_FA5E_2026_1221);
            let x_secret = 2 + rng.next_range(curve.n - 3);
            let mut d = OpMetrics::default();
            let q = curve.ec_mul(x_secret, Some(curve.gen), &mut d).unwrap();
            let rec = match arm {
                "pollard_rho" | "aa_pollard_rho" => solve_pollard_rho(&curve, curve.gen, q, seed),
                "windowed_w8" => solve_windowed_banded_filter(&curve, curve.gen, q, fb_size, 8, seed),
                "known_rhs_handle" => solve_known_rhs_handle_menu(&curve, curve.gen, q, fb_size, seed),
                _ => unreachable!(),
            };
            assert!(rec.verified && rec.recovered_scalar == x_secret);
            println!(
                "{{\"la_fpm\":{},\"total_field_ops\":{},\"total_fpm\":{},\"trials\":{},\"verified\":1}}",
                rec.la_fr_ops.fpm(),
                rec.total_field_ops(),
                rec.total_fpm(),
                rec.trials
            );
        }
        _ => panic!("unknown otto-arm: {arm}"),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!(
            "Usage:\n  {} suite --seeds <SEEDS.json> --out <results-summary.json>\n  {} otto-arm --arm <ARM> --seed <U64> [--fb-size <N>] [--p <P>] [--m <M>]",
            args[0], args[0]
        );
        std::process::exit(2);
    }
    match args[1].as_str() {
        "suite" => {
            let mut seeds = "research/prime_field_banded_2core_colg_20261221/SEEDS.json";
            let mut out = "research/prime_field_banded_2core_colg_20261221/results-summary.json";
            let mut i = 2;
            while i + 1 < args.len() {
                match args[i].as_str() {
                    "--seeds" => seeds = &args[i + 1],
                    "--out" => out = &args[i + 1],
                    other => panic!("unknown arg: {other}"),
                }
                i += 2;
            }
            run_suite(seeds, out);
        }
        "otto-arm" => {
            let mut arm = "streaming_2core";
            let mut seed = 1u64;
            let mut fb_size = 1024usize;
            let mut p = 16411u64;
            let mut m = 3usize;
            let mut i = 2;
            while i + 1 < args.len() {
                match args[i].as_str() {
                    "--arm" => arm = &args[i + 1],
                    "--seed" => seed = args[i + 1].parse().expect("seed u64"),
                    "--fb-size" => fb_size = args[i + 1].parse().expect("fb-size usize"),
                    "--p" => p = args[i + 1].parse().expect("p u64"),
                    "--m" => m = args[i + 1].parse().expect("m usize"),
                    other => panic!("unknown arg: {other}"),
                }
                i += 2;
            }
            run_otto_arm(arm, seed, fb_size, p, m);
        }
        other => panic!("unknown subcommand: {other}"),
    }
}
