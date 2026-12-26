#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;

use gluing_level3_kuhn::curves_and_torsion::{
    audit_prime_field_torsion_and_prym, classify_gl2_f3, find_first_prime_order_trace3_fp,
};
use gluing_level3_kuhn::fields::OpMetrics;
use gluing_level3_kuhn::gluing_extensions::{
    run_stratum1_fp_cell, run_stratum2_fq2_cell, run_stratum3_fq3_cells, solve_stratum1_gluing22,
    verify_classic_icm23_kuhn_cover,
};
use gluing_level3_kuhn::solvers_generic::{
    solve_kuhn_deg3_coset_ic, solve_native_s3_ic, solve_pollard_rho, ArmMetrics,
};

fn arm_to_json(a: &ArmMetrics, indent: &str) -> String {
    format!(
        "{{\n{i}  \"arm_name\": \"{}\",\n{i}  \"fb_size\": {},\n{i}  \"residual_degree\": {},\n{i}  \"extra_unknowns\": {},\n{i}  \"trials\": {},\n{i}  \"rows_collected\": {},\n{i}  \"recovered_scalar\": {},\n{i}  \"verified\": {},\n{i}  \"fpm\": {},\n{i}  \"raw_fq_muls\": {},\n{i}  \"fmul\": {},\n{i}  \"fsqr\": {},\n{i}  \"finv\": {},\n{i}  \"fadd\": {},\n{i}  \"wall_us\": {}\n{i}}}",
        a.arm_name,
        a.fb_size,
        a.residual_degree,
        a.extra_unknowns,
        a.trials,
        a.rows_collected,
        a.recovered_scalar,
        a.verified,
        a.ops.fpm(),
        a.ops.raw_fq_muls(),
        a.ops.fmul,
        a.ops.fsqr,
        a.ops.finv,
        a.ops.fadd,
        a.wall_us,
        i = indent
    )
}

fn geomean(vals: &[f64]) -> f64 {
    assert!(!vals.is_empty());
    let sum_ln: f64 = vals.iter().map(|v| v.ln()).sum();
    (sum_ln / (vals.len() as f64)).exp()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(args[i + 1].clone());
            i += 2;
        } else {
            i += 1;
        }
    }

    let t_start = Instant::now();
    let root_seed: u64 = 2026122103;
    let replicates = [0u64, 1u64];
    let s1_primes = [271u64, 523, 1021, 2029];
    let s1_audit_primes = [251u64, 509, 1021, 2039, 271, 523, 2029];
    let s2_primes = [31u64, 61, 101, 151];
    let s3_primes = [11u64, 17, 23, 31];

    // 0. GL_2(F_3) census, Prym odd-order exclusion, & Planted positive control
    let census = classify_gl2_f3();
    assert_eq!(census.gl2_total, 48);
    assert_eq!(census.trace_zero_total, 18);
    assert_eq!(census.trace_zero_with_det2_anticommutant, 18);
    assert_eq!(census.trace_nonzero_with_det2_anticommutant, 0);
    assert_eq!(census.quad_conj_q_mod3_eq1_roots, 12);
    assert_eq!(census.quad_conj_q_mod3_eq2_roots, 0);

    let mut audit_rows = Vec::new();
    let mut prym_odd_matches_total = 0usize;
    for &p in &s1_audit_primes {
        let row = audit_prime_field_torsion_and_prym(p);
        prym_odd_matches_total += row.rational_2torsion_prym_odd_order_matches;
        audit_rows.push(row);
    }
    assert_eq!(prym_odd_matches_total, 0);
    let icm23_ok = verify_classic_icm23_kuhn_cover(1021);
    assert!(icm23_ok);

    // Planted positive control on p = 523
    let c_plant = find_first_prime_order_trace3_fp(523);
    let x_planted = (42 % (c_plant.n - 1)) + 1;
    let mut m_dummy = OpMetrics::default();
    let q_planted = c_plant
        .ec_mul(x_planted, Some(c_plant.gen), &mut m_dummy)
        .unwrap();
    let (tw_pl, sg_pl, fb_pl) = solve_stratum1_gluing22(&c_plant, q_planted);
    let ku_pl = solve_kuhn_deg3_coset_ic(&c_plant, q_planted, Some(fb_pl), "planted_kuhn");
    let s3_pl = solve_native_s3_ic(&c_plant, q_planted, Some(fb_pl), "planted_s3");
    let rh_pl = solve_pollard_rho(&c_plant, q_planted, root_seed, "planted_rho");
    let planted_all_ok = tw_pl.recovered_scalar == x_planted
        && sg_pl.recovered_scalar == x_planted
        && ku_pl.recovered_scalar == x_planted
        && s3_pl.recovered_scalar == x_planted
        && rh_pl.recovered_scalar == x_planted;
    assert!(planted_all_ok);

    // 1. Stratum 1: F_p (3 | t_E)
    let mut s1_cells = Vec::new();
    for &p in &s1_primes {
        for &rep in &replicates {
            s1_cells.push(run_stratum1_fp_cell(p, rep, root_seed));
        }
    }

    // 2. Stratum 2: F_{q^2} (3 | t_E, non-square C_1 complement)
    let mut s2_cells = Vec::new();
    for &q in &s2_primes {
        for &rep in &replicates {
            s2_cells.push(run_stratum2_fq2_cell(q, rep, root_seed));
        }
    }

    // 3. Stratum 3: F_{q^3} (Panel 3A strict 4 not | #E & Panel 3B Vélu-routed Ciani (2,2,2))
    let mut s3a_cells = Vec::new();
    let mut s3b_cells = Vec::new();
    for &q in &s3_primes {
        let (a_vec, b_vec) = run_stratum3_fq3_cells(q, &replicates, root_seed);
        s3a_cells.extend(a_vec);
        s3b_cells.extend(b_vec);
    }

    // Compute headline ratios & check Pre-Registered Falsifier
    let s1_kuhn_vs_rho: Vec<f64> = s1_cells
        .iter()
        .map(|c| c.kuhn_deg3.ops.fpm() as f64 / c.pollard_rho.ops.fpm() as f64)
        .collect();
    let s1_kuhn_vs_s3: Vec<f64> = s1_cells
        .iter()
        .map(|c| c.kuhn_deg3.ops.fpm() as f64 / c.native_s3.ops.fpm() as f64)
        .collect();
    let s1_kuhn_vs_self22: Vec<f64> = s1_cells
        .iter()
        .map(|c| c.kuhn_deg3.ops.fpm() as f64 / c.self_22.ops.fpm() as f64)
        .collect();

    let s2_kuhn_vs_s3: Vec<f64> = s2_cells
        .iter()
        .map(|c| c.kuhn_deg3_fq2.ops.fpm() as f64 / c.native_s3_fq2.ops.fpm() as f64)
        .collect();
    let s2_kuhn_vs_rho: Vec<f64> = s2_cells
        .iter()
        .map(|c| c.kuhn_deg3_fq2.ops.fpm() as f64 / c.pollard_rho_fq2.ops.fpm() as f64)
        .collect();
    let s2_conj22_speedup_ge61: Vec<f64> = s2_cells
        .iter()
        .filter(|c| c.q >= 61)
        .map(|c| {
            c.admissible_s3_control.ops.fpm() as f64 / c.admissible_conj22_control.ops.fpm() as f64
        })
        .collect();

    let s3a_kuhn_vs_s3: Vec<f64> = s3a_cells
        .iter()
        .map(|c| c.kuhn_deg3_fq3.ops.fpm() as f64 / c.native_s3_fq3.ops.fpm() as f64)
        .collect();
    let s3a_kuhn_vs_rho: Vec<f64> = s3a_cells
        .iter()
        .map(|c| c.kuhn_deg3_fq3.ops.fpm() as f64 / c.pollard_rho_fq3.ops.fpm() as f64)
        .collect();
    let s3b_kuhn_vs_ciani: Vec<f64> = s3b_cells
        .iter()
        .map(|c| c.kuhn_deg3_fq3.ops.fpm() as f64 / c.velu_routed_ciani_222.ops.fpm() as f64)
        .collect();
    let s3b_s3_vs_ciani_ge23: Vec<f64> = s3b_cells
        .iter()
        .filter(|c| c.q >= 23)
        .map(|c| c.native_s3_fq3.ops.fpm() as f64 / c.velu_routed_ciani_222.ops.fpm() as f64)
        .collect();

    let falsifier_s1_sub_rho = s1_cells
        .iter()
        .any(|c| c.kuhn_deg3.ops.fpm() < c.pollard_rho.ops.fpm());
    let falsifier_s2_beats_s3 = s2_cells
        .iter()
        .any(|c| c.kuhn_deg3_fq2.ops.fpm() < c.native_s3_fq2.ops.fpm());
    let falsifier_s3_beats_both = s3b_cells.iter().any(|c| {
        c.kuhn_deg3_fq3.ops.fpm() < c.native_s3_fq3.ops.fpm()
            && c.kuhn_deg3_fq3.ops.fpm() < c.velu_routed_ciani_222.ops.fpm()
    });
    let falsifier_fired = falsifier_s1_sub_rho || falsifier_s2_beats_s3 || falsifier_s3_beats_both;

    let total_blind_solves =
        s1_cells.len() * 5 + s2_cells.len() * 5 + s3a_cells.len() * 3 + s3b_cells.len() * 4;
    let total_wall_ms = t_start.elapsed().as_millis() as u64;

    // Serialize deterministic JSON summary
    let mut audit_json = Vec::new();
    for r in &audit_rows {
        audit_json.push(format!(
            "    {{\"p\": {}, \"p_mod_3\": {}, \"trace3_curves_scanned\": {}, \"prime_order_trace3_curves\": {}, \"cofactor3_odd_order_trace3_curves\": {}, \"rational_2torsion_prym_odd_order_matches\": {}}}",
            r.p, r.p_mod_3, r.trace3_curves_scanned, r.prime_order_trace3_curves, r.cofactor3_odd_order_trace3_curves, r.rational_2torsion_prym_odd_order_matches
        ));
    }

    let mut s1_json = Vec::new();
    for c in &s1_cells {
        s1_json.push(format!(
            "    {{\n      \"p\": {},\n      \"n\": {},\n      \"trace\": {},\n      \"j\": {},\n      \"rep\": {},\n      \"secret_scalar\": {},\n      \"kuhn_vs_rho_fpm_ratio\": {:.4},\n      \"kuhn_vs_s3_fpm_ratio\": {:.4},\n      \"kuhn_vs_self22_fpm_ratio\": {:.4},\n      \"kuhn_deg3\": {},\n      \"twist_22\": {},\n      \"self_22\": {},\n      \"native_s3\": {},\n      \"pollard_rho\": {}\n    }}",
            c.p,
            c.n,
            c.trace,
            c.j,
            c.rep,
            c.secret_scalar,
            c.kuhn_deg3.ops.fpm() as f64 / c.pollard_rho.ops.fpm() as f64,
            c.kuhn_deg3.ops.fpm() as f64 / c.native_s3.ops.fpm() as f64,
            c.kuhn_deg3.ops.fpm() as f64 / c.self_22.ops.fpm() as f64,
            arm_to_json(&c.kuhn_deg3, "      "),
            arm_to_json(&c.twist_22, "      "),
            arm_to_json(&c.self_22, "      "),
            arm_to_json(&c.native_s3, "      "),
            arm_to_json(&c.pollard_rho, "      ")
        ));
    }

    let mut s2_json = Vec::new();
    for c in &s2_cells {
        s2_json.push(format!(
            "    {{\n      \"q\": {},\n      \"q_mod_3\": {},\n      \"fq2_card\": {},\n      \"full_order\": {},\n      \"n\": {},\n      \"trace\": {},\n      \"c1_is_square\": {},\n      \"delta1_is_square\": {},\n      \"level3_conj_galois_admissible\": {},\n      \"velu_odd_neighbors_checked\": {},\n      \"velu_escapes_to_4_div_order\": {},\n      \"rep\": {},\n      \"secret_scalar\": {},\n      \"kuhn_vs_s3_fpm_ratio\": {:.4},\n      \"kuhn_vs_rho_fpm_ratio\": {:.4},\n      \"admissible_conj22_fpm_speedup_vs_s3\": {:.4},\n      \"kuhn_deg3_fq2\": {},\n      \"native_s3_fq2\": {},\n      \"pollard_rho_fq2\": {},\n      \"admissible_conj22_control\": {},\n      \"admissible_s3_control\": {}\n    }}",
            c.q,
            c.q_mod_3,
            c.fq2_card,
            c.full_order,
            c.n,
            c.trace,
            c.c1_is_square,
            c.delta1_is_square,
            c.level3_conj_galois_admissible,
            c.velu_odd_neighbors_checked,
            c.velu_escapes_to_4_div_order,
            c.rep,
            c.secret_scalar,
            c.kuhn_deg3_fq2.ops.fpm() as f64 / c.native_s3_fq2.ops.fpm() as f64,
            c.kuhn_deg3_fq2.ops.fpm() as f64 / c.pollard_rho_fq2.ops.fpm() as f64,
            c.admissible_s3_control.ops.fpm() as f64 / c.admissible_conj22_control.ops.fpm() as f64,
            arm_to_json(&c.kuhn_deg3_fq2, "      "),
            arm_to_json(&c.native_s3_fq2, "      "),
            arm_to_json(&c.pollard_rho_fq2, "      "),
            arm_to_json(&c.admissible_conj22_control, "      "),
            arm_to_json(&c.admissible_s3_control, "      ")
        ));
    }

    let mut s3a_json = Vec::new();
    for c in &s3a_cells {
        s3a_json.push(format!(
            "    {{\n      \"q\": {},\n      \"fq3_card\": {},\n      \"full_order\": {},\n      \"n\": {},\n      \"trace\": {},\n      \"velu_neighbors_checked\": {},\n      \"ciani_escapes_found\": {},\n      \"rep\": {},\n      \"secret_scalar\": {},\n      \"kuhn_vs_s3_fpm_ratio\": {:.4},\n      \"kuhn_vs_rho_fpm_ratio\": {:.4},\n      \"kuhn_deg3_fq3\": {},\n      \"native_s3_fq3\": {},\n      \"pollard_rho_fq3\": {}\n    }}",
            c.q,
            c.fq3_card,
            c.full_order,
            c.n,
            c.trace,
            c.velu_neighbors_checked,
            c.ciani_escapes_found,
            c.rep,
            c.secret_scalar,
            c.kuhn_deg3_fq3.ops.fpm() as f64 / c.native_s3_fq3.ops.fpm() as f64,
            c.kuhn_deg3_fq3.ops.fpm() as f64 / c.pollard_rho_fq3.ops.fpm() as f64,
            arm_to_json(&c.kuhn_deg3_fq3, "      "),
            arm_to_json(&c.native_s3_fq3, "      "),
            arm_to_json(&c.pollard_rho_fq3, "      ")
        ));
    }

    let mut s3b_json = Vec::new();
    for c in &s3b_cells {
        s3b_json.push(format!(
            "    {{\n      \"q\": {},\n      \"fq3_card\": {},\n      \"full_order\": {},\n      \"n\": {},\n      \"origin_rational_2torsion_roots\": {},\n      \"velu_route_degree\": {},\n      \"rep\": {},\n      \"secret_scalar\": {},\n      \"kuhn_vs_velu_ciani_fpm_ratio\": {:.4},\n      \"s3_vs_velu_ciani_fpm_speedup\": {:.4},\n      \"kuhn_deg3_fq3\": {},\n      \"velu_routed_ciani_222\": {},\n      \"native_s3_fq3\": {},\n      \"pollard_rho_fq3\": {}\n    }}",
            c.q,
            c.fq3_card,
            c.full_order,
            c.n,
            c.origin_rational_2torsion_roots,
            c.velu_route_degree,
            c.rep,
            c.secret_scalar,
            c.kuhn_deg3_fq3.ops.fpm() as f64 / c.velu_routed_ciani_222.ops.fpm() as f64,
            c.native_s3_fq3.ops.fpm() as f64 / c.velu_routed_ciani_222.ops.fpm() as f64,
            arm_to_json(&c.kuhn_deg3_fq3, "      "),
            arm_to_json(&c.velu_routed_ciani_222, "      "),
            arm_to_json(&c.native_s3_fq3, "      "),
            arm_to_json(&c.pollard_rho_fq3, "      ")
        ));
    }

    let summary = format!(
        "{{\n  \"schema\": \"gluing-level3-kuhn-results/v1\",\n  \"study_id\": \"GLUING-LEVEL3-AND-KUHN-EXTENSION-20261221\",\n  \"root_seed\": {},\n  \"falsifier_fired\": {},\n  \"verdict\": \"{}\",\n  \"total_blind_solves_verified\": {},\n  \"planted_positive_control_passed\": {},\n  \"classic_icm23_cover_verified\": {},\n  \"total_wall_ms\": {},\n  \"gl2_f3_census\": {{\n    \"gl2_total\": {},\n    \"trace_zero_total\": {},\n    \"trace_zero_with_det2_anticommutant\": {},\n    \"trace_nonzero_with_det2_anticommutant\": {},\n    \"quad_conj_q_mod3_eq1_roots\": {},\n    \"quad_conj_q_mod3_eq2_roots\": {},\n    \"rational_2torsion_prym_odd_order_matches\": {}\n  }},\n  \"headline_geomeans\": {{\n    \"stratum1_kuhn_over_rho_fpm\": {:.4},\n    \"stratum1_kuhn_over_s3_fpm\": {:.4},\n    \"stratum1_kuhn_over_self22_fpm\": {:.4},\n    \"stratum2_kuhn_over_s3_fpm\": {:.4},\n    \"stratum2_kuhn_over_rho_fpm\": {:.4},\n    \"stratum2_admissible_conj22_speedup_ge61_fpm\": {:.4},\n    \"stratum3a_kuhn_over_s3_fpm\": {:.4},\n    \"stratum3a_kuhn_over_rho_fpm\": {:.4},\n    \"stratum3b_kuhn_over_velu_ciani_fpm\": {:.4},\n    \"stratum3b_velu_ciani_speedup_over_s3_ge23_fpm\": {:.4}\n  }},\n  \"prime_torsion_prym_audit\": [\n{}\n  ],\n  \"stratum1_fp_cells\": [\n{}\n  ],\n  \"stratum2_fq2_cells\": [\n{}\n  ],\n  \"stratum3_panel3a_cells\": [\n{}\n  ],\n  \"stratum3_panel3b_cells\": [\n{}\n  ]\n}}\n",
        root_seed,
        falsifier_fired,
        if falsifier_fired {
            "falsifier-fired-open-lead"
        } else {
            "closed-for-tested-mechanism-conservation-holds"
        },
        total_blind_solves,
        planted_all_ok,
        icm23_ok,
        total_wall_ms,
        census.gl2_total,
        census.trace_zero_total,
        census.trace_zero_with_det2_anticommutant,
        census.trace_nonzero_with_det2_anticommutant,
        census.quad_conj_q_mod3_eq1_roots,
        census.quad_conj_q_mod3_eq2_roots,
        prym_odd_matches_total,
        geomean(&s1_kuhn_vs_rho),
        geomean(&s1_kuhn_vs_s3),
        geomean(&s1_kuhn_vs_self22),
        geomean(&s2_kuhn_vs_s3),
        geomean(&s2_kuhn_vs_rho),
        geomean(&s2_conj22_speedup_ge61),
        geomean(&s3a_kuhn_vs_s3),
        geomean(&s3a_kuhn_vs_rho),
        geomean(&s3b_kuhn_vs_ciani),
        geomean(&s3b_s3_vs_ciani_ge23),
        audit_json.join(",\n"),
        s1_json.join(",\n"),
        s2_json.join(",\n"),
        s3a_json.join(",\n"),
        s3b_json.join(",\n"),
    );

    if let Some(p) = out_path {
        fs::write(&p, &summary).expect("failed to write results-summary.json");
        println!("Wrote summary to {p} ({} ms, {total_blind_solves} verified solves, falsifier_fired={falsifier_fired})", total_wall_ms);
    } else {
        print!("{summary}");
    }
}
