#![forbid(unsafe_code)]

//! Executable benchmark driver for LHW-MODULAR-FILTER-PRICE-20261223.
//! Emits structured JSON to `--out <path>` covering Panel 1 (140 exact residue cells + controls)
//! and Panel 2 (4,480 E2E verified prime-order E(F_p) solves across 4 matched algorithms).

use lhw_modular_filter_price::{
    analyze_panel1_cell, binom_u64, dp_residue_histogram, run_panel1_controls,
    sample_uniform_lhw, scalar_mul_verify, solve_coppersmith_split_mitm,
    solve_cyclefree_pollard_rho, solve_group_mod_m_guess, solve_planted_visible_mod_m,
    verify_curve_invariants, BucketedList, Point, SplitMix64, CURVE_A, CURVE_B, EXPECTED_J_INV,
    GEN_PX, GEN_PY, ORDER_N, P,
};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

struct Panel2Aggregate {
    m: usize,
    w: usize,
    universe_size: u64,
    family: &'static str,
    modulus: usize,
    arm: &'static str,
    n_targets: usize,
    verified: usize,
    mean_group_ops: f64,
    mean_ops30: f64,
    mean_wall_ms: f64,
    mean_candidate_pairs: f64,
    mean_peak_table: f64,
    mean_guesses: f64,
    g_m: usize,
    a_m_theory: f64,
    ops30_ratio_vs_mitm: f64,
    ops30_ratio_vs_visible: f64,
    worst_case_gm_ops30_bound: f64,
}

fn json_opt_u64(v: Option<u64>) -> String {
    match v {
        Some(x) => x.to_string(),
        None => "null".to_string(),
    }
}

fn json_opt_usize(v: Option<usize>) -> String {
    match v {
        Some(x) => x.to_string(),
        None => "null".to_string(),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = PathBuf::from(
        "research/prime_field_lhw_modular_filter_price_20261223/results/measurements.json",
    );
    let mut idx = 1usize;
    while idx < args.len() {
        if args[idx] == "--out" && idx + 1 < args.len() {
            out_path = PathBuf::from(&args[idx + 1]);
            idx += 2;
        } else {
            idx += 1;
        }
    }

    let t_start = Instant::now();
    verify_curve_invariants();

    // -----------------------------------------------------------------------
    // Panel 1: Exact residue-image census across 7 regimes x 20 moduli + controls
    // -----------------------------------------------------------------------
    let panel1_regimes: [(usize, usize); 7] = [
        (16, 4),
        (20, 4),
        (24, 4),
        (24, 5),
        (32, 4),
        (32, 5),
        (40, 4),
    ];

    let panel1_moduli: [(&'static str, Option<usize>, usize); 20] = [
        ("mersenne", Some(4), 15),
        ("mersenne", Some(5), 31),
        ("mersenne", Some(6), 63),
        ("mersenne", Some(7), 127),
        ("mersenne", Some(8), 255),
        ("mersenne", Some(9), 511),
        ("mersenne", Some(10), 1023),
        ("mersenne", Some(12), 4095),
        ("fermat", Some(4), 17),
        ("fermat", Some(5), 33),
        ("fermat", Some(6), 65),
        ("fermat", Some(7), 129),
        ("fermat", Some(8), 257),
        ("prime", None, 17),
        ("prime", None, 31),
        ("prime", None, 61),
        ("prime", None, 127),
        ("prime", None, 251),
        ("prime", None, 509),
        ("prime", None, 1021),
    ];

    let mut panel1_rows = Vec::with_capacity(panel1_regimes.len() * panel1_moduli.len());
    for &(m, w) in &panel1_regimes {
        for &(family, k_param, modulus) in &panel1_moduli {
            panel1_rows.push(analyze_panel1_cell(m, w, family, k_param, modulus));
        }
    }

    let null1_seeds = [
        2_026_122_301u64,
        2_026_122_302,
        2_026_122_303,
        2_026_122_304,
        2_026_122_305,
    ];
    let (planted_controls, decay_ladder, w_clu_rows, null_rows) =
        run_panel1_controls(&panel1_regimes, 2_026_122_310, &null1_seeds);

    let panel1_min_r_worst = panel1_rows
        .iter()
        .map(|r| r.r_worst)
        .fold(f64::INFINITY, f64::min);
    let panel1_min_r_avg = panel1_rows
        .iter()
        .map(|r| r.r_avg)
        .fold(f64::INFINITY, f64::min);
    let panel1_min_conservation_ratio = panel1_rows
        .iter()
        .map(|r| r.conservation_ratio)
        .fold(f64::INFINITY, f64::min);
    let panel1_max_nonfold_dm_over_sqrt = panel1_rows
        .iter()
        .filter(|r| r.family == "prime" && (r.modulus as u64) <= r.universe_size)
        .map(|r| r.d_m_over_sqrt_m)
        .fold(0.0f64, f64::max);
    let all_dp_exact = panel1_rows
        .iter()
        .all(|r| r.dp_exhaustive_exact_match && r.first_moment_exact_match);
    let all_fold_bounds_hold = panel1_rows
        .iter()
        .all(|r| r.fold_lower_bound.is_none_or(|lb| (r.g_m as u64) >= lb));
    let all_planted_m5_pass = planted_controls.iter().all(|c| c.passes_m5);

    // Check strict monotonicity of decay ladder for each (m, w) cell.
    let mut decay_monotone = true;
    for chunk in decay_ladder.as_chunks::<5>().0 {
        for i in 0..4 {
            if chunk[i].d_255 <= chunk[i + 1].d_255 {
                decay_monotone = false;
            }
        }
    }

    // -----------------------------------------------------------------------
    // Panel 2: E2E prime-order E(F_p) LHW-ECDLP benchmark
    // -----------------------------------------------------------------------
    let panel2_regimes: [(usize, usize); 5] = [(20, 4), (24, 4), (24, 5), (32, 4), (32, 5)];
    let panel2_moduli: [(&'static str, usize); 4] = [
        ("prime", 61),
        ("mersenne", 63),
        ("fermat", 65),
        ("mersenne", 255),
    ];
    let n_targets = 64usize;

    let mut target_rng = SplitMix64::new(2_026_122_320);
    let mut panel2_rows: Vec<Panel2Aggregate> = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;

    for &(m, w) in &panel2_regimes {
        let u_size = binom_u64(m, w);
        let mut targets: Vec<(u64, Point)> = Vec::with_capacity(n_targets);
        for _ in 0..n_targets {
            let x = sample_uniform_lhw(m, w, &mut target_rng);
            let q = scalar_mul_verify(x, Point::GEN);
            targets.push((x, q));
        }

        // Arm 3: coppersmith_split_mitm (unfiltered baseline)
        let mut mitm_gops = 0u64;
        let mut mitm_ops30 = 0u64;
        let mut mitm_pairs = 0u64;
        let mut mitm_peak = 0u64;
        let mut mitm_trials = 0u64;
        let mut mitm_ver = 0usize;
        let t_mitm = Instant::now();
        for (ti, &(x, q)) in targets.iter().enumerate() {
            let seed = 2_026_122_330u64
                ^ ((m as u64) << 24)
                ^ ((w as u64) << 16)
                ^ (ti as u64);
            let res = solve_coppersmith_split_mitm(m, w, q, seed);
            assert!(res.verified && res.x_recovered == x);
            mitm_ver += usize::from(res.verified);
            mitm_gops += res.ops.group_ops;
            mitm_ops30 += res.ops.ops30();
            mitm_pairs += res.ops.candidate_pairs;
            mitm_peak += res.ops.peak_table_entries;
            mitm_trials += res.guesses_used;
        }
        let mitm_ms = t_mitm.elapsed().as_secs_f64() * 1000.0;
        let mitm_mean_ops30 = (mitm_ops30 as f64) / (n_targets as f64);
        total_solves += n_targets;
        total_verified += mitm_ver;
        panel2_rows.push(Panel2Aggregate {
            m,
            w,
            universe_size: u_size,
            family: "none",
            modulus: 0,
            arm: "coppersmith_split_mitm",
            n_targets,
            verified: mitm_ver,
            mean_group_ops: (mitm_gops as f64) / (n_targets as f64),
            mean_ops30: mitm_mean_ops30,
            mean_wall_ms: mitm_ms / (n_targets as f64),
            mean_candidate_pairs: (mitm_pairs as f64) / (n_targets as f64),
            mean_peak_table: (mitm_peak as f64) / (n_targets as f64),
            mean_guesses: (mitm_trials as f64) / (n_targets as f64),
            g_m: 1,
            a_m_theory: 1.0,
            ops30_ratio_vs_mitm: 1.0,
            ops30_ratio_vs_visible: 1.0,
            worst_case_gm_ops30_bound: mitm_mean_ops30,
        });

        // Arm 4: cyclefree_pollard_rho (W = 16 generic interval baseline)
        let mut rho_gops = 0u64;
        let mut rho_ops30 = 0u64;
        let mut rho_peak = 0u64;
        let mut rho_attempts = 0u64;
        let mut rho_ver = 0usize;
        let t_rho = Instant::now();
        for (ti, &(x, q)) in targets.iter().enumerate() {
            let seed = 2_026_122_340u64
                ^ ((m as u64) << 24)
                ^ ((w as u64) << 16)
                ^ (ti as u64);
            let res = solve_cyclefree_pollard_rho(m, w, q, seed);
            assert!(res.verified && res.x_recovered == x);
            rho_ver += usize::from(res.verified);
            rho_gops += res.ops.group_ops;
            rho_ops30 += res.ops.ops30();
            rho_peak += res.ops.peak_table_entries;
            rho_attempts += res.guesses_used;
        }
        let rho_ms = t_rho.elapsed().as_secs_f64() * 1000.0;
        let rho_mean_ops30 = (rho_ops30 as f64) / (n_targets as f64);
        total_solves += n_targets;
        total_verified += rho_ver;
        panel2_rows.push(Panel2Aggregate {
            m,
            w,
            universe_size: u_size,
            family: "none",
            modulus: 0,
            arm: "cyclefree_pollard_rho",
            n_targets,
            verified: rho_ver,
            mean_group_ops: (rho_gops as f64) / (n_targets as f64),
            mean_ops30: rho_mean_ops30,
            mean_wall_ms: rho_ms / (n_targets as f64),
            mean_candidate_pairs: 0.0,
            mean_peak_table: (rho_peak as f64) / (n_targets as f64),
            mean_guesses: (rho_attempts as f64) / (n_targets as f64),
            g_m: 1,
            a_m_theory: (u_size as f64).sqrt(),
            ops30_ratio_vs_mitm: rho_mean_ops30 / mitm_mean_ops30,
            ops30_ratio_vs_visible: 1.0,
            worst_case_gm_ops30_bound: rho_mean_ops30,
        });

        // Arms 1 & 2 across all 4 moduli: prime 61, Mersenne 63, Fermat 65, Mersenne 255
        for &(family, modulus) in &panel2_moduli {
            let l1 = BucketedList::build_full(m, w / 2, modulus);
            let l2 = BucketedList::build_full(m, w - w / 2, modulus);
            let hist = dp_residue_histogram(m, w, modulus);
            let mut order_desc: Vec<(usize, u64)> = hist
                .iter()
                .enumerate()
                .filter(|&(_, &c)| c > 0)
                .map(|(r, &c)| (r, c))
                .collect();
            order_desc.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
            let desc_residues: Vec<usize> = order_desc.iter().map(|&(r, _)| r).collect();
            let mut canon_residues: Vec<usize> = desc_residues.clone();
            canon_residues.sort_unstable();
            let g_m = desc_residues.len();
            let mut weighted_rank = 0u128;
            for (rank0, &(_, cnt)) in order_desc.iter().enumerate() {
                weighted_rank += u128::from((rank0 + 1) as u64) * u128::from(cnt);
            }
            let a_m_theory = (weighted_rank as f64) / (u_size as f64);

            // Arm 1: planted_visible_mod_M_rep (positive control)
            let mut v_gops = 0u64;
            let mut v_ops30 = 0u64;
            let mut v_pairs = 0u64;
            let mut v_peak = 0u64;
            let mut v_ver = 0usize;
            let t_vis = Instant::now();
            for &(x, q) in &targets {
                let r = (x % (modulus as u64)) as usize;
                let res = solve_planted_visible_mod_m(m, w, modulus, q, r, &l1, &l2);
                assert!(res.verified && res.x_recovered == x);
                v_ver += usize::from(res.verified);
                v_gops += res.ops.group_ops;
                v_ops30 += res.ops.ops30();
                v_pairs += res.ops.candidate_pairs;
                v_peak += res.ops.peak_table_entries;
            }
            let vis_ms = t_vis.elapsed().as_secs_f64() * 1000.0;
            let vis_mean_ops30 = (v_ops30 as f64) / (n_targets as f64);
            total_solves += n_targets;
            total_verified += v_ver;
            panel2_rows.push(Panel2Aggregate {
                m,
                w,
                universe_size: u_size,
                family,
                modulus,
                arm: "planted_visible_mod_M_rep",
                n_targets,
                verified: v_ver,
                mean_group_ops: (v_gops as f64) / (n_targets as f64),
                mean_ops30: vis_mean_ops30,
                mean_wall_ms: vis_ms / (n_targets as f64),
                mean_candidate_pairs: (v_pairs as f64) / (n_targets as f64),
                mean_peak_table: (v_peak as f64) / (n_targets as f64),
                mean_guesses: 1.0,
                g_m,
                a_m_theory,
                ops30_ratio_vs_mitm: vis_mean_ops30 / mitm_mean_ops30,
                ops30_ratio_vs_visible: 1.0,
                worst_case_gm_ops30_bound: vis_mean_ops30,
            });

            // Arm 2a: group_mod_M_rep_guess (optimal descending-mass ordering)
            let mut g_gops = 0u64;
            let mut g_ops30 = 0u64;
            let mut g_pairs = 0u64;
            let mut g_peak = 0u64;
            let mut g_guesses = 0u64;
            let mut g_ver = 0usize;
            let mut max_single_ops30 = 0u64;
            let t_grp = Instant::now();
            for &(x, q) in &targets {
                let res = solve_group_mod_m_guess(m, w, modulus, q, &desc_residues, &l1, &l2);
                assert!(res.verified && res.x_recovered == x);
                g_ver += usize::from(res.verified);
                g_gops += res.ops.group_ops;
                let o30 = res.ops.ops30();
                g_ops30 += o30;
                if o30 > max_single_ops30 {
                    max_single_ops30 = o30;
                }
                g_pairs += res.ops.candidate_pairs;
                g_peak += res.ops.peak_table_entries;
                g_guesses += res.guesses_used;
            }
            let grp_ms = t_grp.elapsed().as_secs_f64() * 1000.0;
            let grp_mean_ops30 = (g_ops30 as f64) / (n_targets as f64);
            let mean_guesses_desc = (g_guesses as f64) / (n_targets as f64);
            // Worst-case G_M-pass ops30 bound: (G_M / mean_guesses) * mean_ops30 (at least max_single_ops30).
            let worst_bound = ((g_m as f64) / mean_guesses_desc * grp_mean_ops30)
                .max(max_single_ops30 as f64);
            total_solves += n_targets;
            total_verified += g_ver;
            panel2_rows.push(Panel2Aggregate {
                m,
                w,
                universe_size: u_size,
                family,
                modulus,
                arm: "group_mod_M_rep_guess",
                n_targets,
                verified: g_ver,
                mean_group_ops: (g_gops as f64) / (n_targets as f64),
                mean_ops30: grp_mean_ops30,
                mean_wall_ms: grp_ms / (n_targets as f64),
                mean_candidate_pairs: (g_pairs as f64) / (n_targets as f64),
                mean_peak_table: (g_peak as f64) / (n_targets as f64),
                mean_guesses: mean_guesses_desc,
                g_m,
                a_m_theory,
                ops30_ratio_vs_mitm: grp_mean_ops30 / mitm_mean_ops30,
                ops30_ratio_vs_visible: grp_mean_ops30 / vis_mean_ops30,
                worst_case_gm_ops30_bound: worst_bound,
            });

            // Arm 2b: group_mod_M_rep_guess_canon (canonical ascending residue order)
            let mut c_gops = 0u64;
            let mut c_ops30 = 0u64;
            let mut c_pairs = 0u64;
            let mut c_peak = 0u64;
            let mut c_guesses = 0u64;
            let mut c_ver = 0usize;
            let t_can = Instant::now();
            for &(x, q) in &targets {
                let res = solve_group_mod_m_guess(m, w, modulus, q, &canon_residues, &l1, &l2);
                assert!(res.verified && res.x_recovered == x);
                c_ver += usize::from(res.verified);
                c_gops += res.ops.group_ops;
                c_ops30 += res.ops.ops30();
                c_pairs += res.ops.candidate_pairs;
                c_peak += res.ops.peak_table_entries;
                c_guesses += res.guesses_used;
            }
            let can_ms = t_can.elapsed().as_secs_f64() * 1000.0;
            let can_mean_ops30 = (c_ops30 as f64) / (n_targets as f64);
            total_solves += n_targets;
            total_verified += c_ver;
            panel2_rows.push(Panel2Aggregate {
                m,
                w,
                universe_size: u_size,
                family,
                modulus,
                arm: "group_mod_M_rep_guess_canon",
                n_targets,
                verified: c_ver,
                mean_group_ops: (c_gops as f64) / (n_targets as f64),
                mean_ops30: can_mean_ops30,
                mean_wall_ms: can_ms / (n_targets as f64),
                mean_candidate_pairs: (c_pairs as f64) / (n_targets as f64),
                mean_peak_table: (c_peak as f64) / (n_targets as f64),
                mean_guesses: (c_guesses as f64) / (n_targets as f64),
                g_m,
                a_m_theory,
                ops30_ratio_vs_mitm: can_mean_ops30 / mitm_mean_ops30,
                ops30_ratio_vs_visible: can_mean_ops30 / vis_mean_ops30,
                worst_case_gm_ops30_bound: worst_bound,
            });
        }
    }

    let elapsed_s = t_start.elapsed().as_secs_f64();
    let panel2_exact_recovery_rate = (total_verified as f64) / (total_solves as f64);

    let panel2_min_group_vs_mitm_ops30_ratio = panel2_rows
        .iter()
        .filter(|r| r.arm == "group_mod_M_rep_guess" || r.arm == "group_mod_M_rep_guess_canon")
        .map(|r| r.ops30_ratio_vs_mitm)
        .fold(f64::INFINITY, f64::min);
    let panel2_max_group_vs_mitm_ops30_ratio = panel2_rows
        .iter()
        .filter(|r| r.arm == "group_mod_M_rep_guess" || r.arm == "group_mod_M_rep_guess_canon")
        .map(|r| r.ops30_ratio_vs_mitm)
        .fold(0.0f64, f64::max);
    let panel2_min_group_vs_visible_ops30_ratio = panel2_rows
        .iter()
        .filter(|r| r.arm == "group_mod_M_rep_guess")
        .map(|r| r.ops30_ratio_vs_visible)
        .fold(f64::INFINITY, f64::min);
    let panel2_max_visible_vs_mitm_ops30_ratio = panel2_rows
        .iter()
        .filter(|r| r.arm == "planted_visible_mod_M_rep")
        .map(|r| r.ops30_ratio_vs_mitm)
        .fold(0.0f64, f64::max);

    let falsifier_triggered = !all_fold_bounds_hold
        || panel1_min_r_worst <= 0.25
        || panel2_min_group_vs_mitm_ops30_ratio < 0.90
        || panel1_min_conservation_ratio < 1.0;

    // -----------------------------------------------------------------------
    // Serialize structured JSON (zero external crates)
    // -----------------------------------------------------------------------
    let mut j = String::with_capacity(128 * 1024);
    j.push_str("{\n");
    j.push_str("  \"experiment\": \"LHW-MODULAR-FILTER-PRICE-20261223\",\n");
    j.push_str("  \"atlas_lead\": \"LEAD-RHO-lhw-modular-filter-price\",\n");
    j.push_str("  \"hypothesis_ref\": \"H-LHW-371a91\",\n");
    j.push_str("  \"experiment_ref\": \"EXP-LHW-9adf78\",\n");
    j.push_str(&format!(
        "  \"curve\": {{\"label\": \"mersenne61_ord\", \"p\": \"{P}\", \"a\": \"{CURVE_A}\", \"b\": \"{CURVE_B}\", \"n\": \"{ORDER_N}\", \"j_invariant\": \"{EXPECTED_J_INV}\", \"px\": \"{GEN_PX}\", \"py\": \"{GEN_PY}\"}},\n"
    ));
    j.push_str(&format!("  \"elapsed_s\": {elapsed_s:.6},\n"));
    j.push_str(&format!("  \"panel1_total_cells\": {},\n", panel1_rows.len()));
    j.push_str(&format!("  \"panel1_all_dp_exhaustive_match\": {all_dp_exact},\n"));
    j.push_str(&format!("  \"panel1_all_fold_bounds_hold\": {all_fold_bounds_hold},\n"));
    j.push_str(&format!("  \"panel1_all_planted_m5_pass\": {all_planted_m5_pass},\n"));
    j.push_str(&format!("  \"panel1_decay_monotone\": {decay_monotone},\n"));
    j.push_str(&format!("  \"panel1_min_r_worst\": {panel1_min_r_worst:.6},\n"));
    j.push_str(&format!("  \"panel1_min_r_avg\": {panel1_min_r_avg:.6},\n"));
    j.push_str(&format!(
        "  \"panel1_min_conservation_ratio\": {panel1_min_conservation_ratio:.6},\n"
    ));
    j.push_str(&format!(
        "  \"panel1_max_nonfold_dm_over_sqrt\": {panel1_max_nonfold_dm_over_sqrt:.6},\n"
    ));
    j.push_str(&format!("  \"panel2_total_solves\": {total_solves},\n"));
    j.push_str(&format!("  \"panel2_total_verified\": {total_verified},\n"));
    j.push_str(&format!(
        "  \"panel2_exact_recovery_rate\": {panel2_exact_recovery_rate:.6},\n"
    ));
    j.push_str(&format!(
        "  \"panel2_min_group_vs_mitm_ops30_ratio\": {panel2_min_group_vs_mitm_ops30_ratio:.6},\n"
    ));
    j.push_str(&format!(
        "  \"panel2_max_group_vs_mitm_ops30_ratio\": {panel2_max_group_vs_mitm_ops30_ratio:.6},\n"
    ));
    j.push_str(&format!(
        "  \"panel2_min_group_vs_visible_ops30_ratio\": {panel2_min_group_vs_visible_ops30_ratio:.6},\n"
    ));
    j.push_str(&format!(
        "  \"panel2_max_visible_vs_mitm_ops30_ratio\": {panel2_max_visible_vs_mitm_ops30_ratio:.6},\n"
    ));
    j.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    j.push_str("  \"panel1_rows\": [\n");
    for (i, r) in panel1_rows.iter().enumerate() {
        let comma = if i + 1 < panel1_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"m\": {}, \"w\": {}, \"universe_size\": {}, \"family\": \"{}\", \"k\": {}, \"modulus\": {}, \"g_m\": {}, \"a_m\": {:.6}, \"avg_bucket_size\": {:.6}, \"n_max\": {}, \"d_m\": {:.6}, \"d_m_over_sqrt_m\": {:.6}, \"g_m_over_m\": {:.6}, \"a_m_over_m\": {:.6}, \"fold_lower_bound\": {}, \"mersenne_upper_bound\": {}, \"b_baseline\": {:.3}, \"c_m_worst\": {:.3}, \"c_m_avg\": {:.3}, \"r_worst\": {:.6}, \"r_avg\": {:.6}, \"disjoint_total_pairs\": {}, \"disjoint_covered_pairs\": {}, \"conservation_ratio\": {:.6}, \"dp_exhaustive_exact_match\": {}, \"first_moment_exact_match\": {}}}{comma}\n",
            r.m,
            r.w,
            r.universe_size,
            r.family,
            json_opt_usize(r.k_param),
            r.modulus,
            r.g_m,
            r.a_m,
            r.avg_bucket_size,
            r.n_max,
            r.d_m,
            r.d_m_over_sqrt_m,
            r.g_m_over_m,
            r.a_m_over_m,
            json_opt_u64(r.fold_lower_bound),
            json_opt_u64(r.mersenne_upper_bound),
            r.b_baseline,
            r.c_m_worst,
            r.c_m_avg,
            r.r_worst,
            r.r_avg,
            r.disjoint_total_pairs,
            r.disjoint_covered_pairs,
            r.conservation_ratio,
            r.dp_exhaustive_exact_match,
            r.first_moment_exact_match
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel1_planted_controls\": [\n");
    for (i, c) in planted_controls.iter().enumerate() {
        let comma = if i + 1 < planted_controls.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"m\": {}, \"w\": {}, \"pc_size\": {}, \"g_255\": {}, \"d_255\": {:.6}, \"r_worst\": {:.6}, \"passes_m5\": {}}}{comma}\n",
            c.m, c.w, c.pc_size, c.g_255, c.d_255, c.r_worst, c.passes_m5
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel1_decay_ladder\": [\n");
    for (i, d) in decay_ladder.iter().enumerate() {
        let comma = if i + 1 < decay_ladder.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"m\": {}, \"w\": {}, \"q\": {:.2}, \"g_255\": {}, \"d_255\": {:.6}}}{comma}\n",
            d.m, d.w, d.q, d.g_255, d.d_255
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel1_w_clu_descriptive\": [\n");
    for (i, wrow) in w_clu_rows.iter().enumerate() {
        let comma = if i + 1 < w_clu_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"m\": {}, \"w\": {}, \"size\": {}, \"g_255\": {}, \"d_255_over_sqrt_255\": {:.6}, \"r_worst_vs_kangaroo\": {:.6}}}{comma}\n",
            wrow.m, wrow.w, wrow.size, wrow.g_255, wrow.d_255_over_sqrt_255, wrow.r_worst_vs_kangaroo
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel1_null_controls\": [\n");
    for (i, nrow) in null_rows.iter().enumerate() {
        let comma = if i + 1 < null_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"m\": {}, \"w\": {}, \"modulus\": {}, \"w_g_m\": {}, \"null1_mean_g_m\": {:.4}, \"null1_mean_d_m\": {:.6}, \"null2_interval_g_m\": {}, \"null2_interval_d_m\": {:.6}}}{comma}\n",
            nrow.m,
            nrow.w,
            nrow.modulus,
            nrow.w_g_m,
            nrow.null1_mean_g_m,
            nrow.null1_mean_d_m,
            nrow.null2_interval_g_m,
            nrow.null2_interval_d_m
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel2_rows\": [\n");
    for (i, r) in panel2_rows.iter().enumerate() {
        let comma = if i + 1 < panel2_rows.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"m\": {}, \"w\": {}, \"universe_size\": {}, \"family\": \"{}\", \"modulus\": {}, \"arm\": \"{}\", \"n_targets\": {}, \"verified\": {}, \"mean_group_ops\": {:.3}, \"mean_ops30\": {:.3}, \"mean_wall_ms\": {:.4}, \"mean_candidate_pairs\": {:.3}, \"mean_peak_table\": {:.3}, \"mean_guesses\": {:.4}, \"g_m\": {}, \"a_m_theory\": {:.6}, \"ops30_ratio_vs_mitm\": {:.6}, \"ops30_ratio_vs_visible\": {:.6}, \"worst_case_gm_ops30_bound\": {:.3}}}{comma}\n",
            r.m,
            r.w,
            r.universe_size,
            r.family,
            r.modulus,
            r.arm,
            r.n_targets,
            r.verified,
            r.mean_group_ops,
            r.mean_ops30,
            r.mean_wall_ms,
            r.mean_candidate_pairs,
            r.mean_peak_table,
            r.mean_guesses,
            r.g_m,
            r.a_m_theory,
            r.ops30_ratio_vs_mitm,
            r.ops30_ratio_vs_visible,
            r.worst_case_gm_ops30_bound
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, j).expect("failed to write measurements JSON");
    println!(
        "LHW-MODULAR-FILTER-PRICE-20261223 complete in {:.3}s | Panel1: {} exact cells (min R_worst={:.4}, min conservation={:.6}) | Panel2: {}/{} verified (min group/mitm ops30={:.2}x) | falsifier={}",
        elapsed_s,
        panel1_rows.len(),
        panel1_min_r_worst,
        panel1_min_conservation_ratio,
        total_verified,
        total_solves,
        panel2_min_group_vs_mitm_ops30_ratio,
        falsifier_triggered
    );
}
