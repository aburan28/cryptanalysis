#![forbid(unsafe_code)]

//! Wave 98D CLI runner: executes Panels 1-4 deterministically from SEEDS.json
//! and emits structured JSON results to `--out`.

use prime_sat_cdcl_ec::{
    audit_bit_correlations, bonferroni_z_crit, build_ec_scalarmul_cnf, eval_shift_xor_control,
    extract_key_from_model, generate_full_rank_gf2_system, generate_prime_order_curve, ols_fit,
    pollard_rho_negation_w16, solve_gf2_xorsat, verify_cnf_model, verify_gf2_solution, CdclSolver,
    DecisionMode, OlsFit, SolveOutcome, SplitMix64,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_f64(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.6}")
    } else {
        "0.0".to_string()
    }
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{},\"intercept\":{},\"r2\":{},\"ci95_lo\":{},\"ci95_hi\":{}}}",
        fit.n,
        fmt_f64(fit.slope),
        fmt_f64(fit.intercept),
        fmt_f64(fit.r2),
        fmt_f64(fit.ci95_lo),
        fmt_f64(fit.ci95_hi),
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
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    // Verify SEEDS.json exists and matches our preregistered study manifest.
    let seeds_raw = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    assert!(
        seeds_raw.contains("PRIME-SAT-CDCL-TSEITIN-ALGEBRAIC-DEGREE-EC-SCALARMUL-20261225"),
        "SEEDS.json study_id mismatch"
    );

    let total_t0 = Instant::now();

    // ========================================================================
    // PANEL 1A: Positive Control A1 — Polynomial GF(2) XOR-SAT (48 systems)
    // ========================================================================
    let mut rng_p1a = SplitMix64::new(202612259811);
    let p1a_dims = [16usize, 24, 32, 48];
    let p1a_seeds_per_dim = 12usize;
    let mut p1a_rows_json = Vec::new();
    let mut p1a_xs_n = Vec::new();
    let mut p1a_xs_log2n = Vec::new();
    let mut p1a_ys_log2ops = Vec::new();
    let mut p1a_verified = 0usize;

    for &n in &p1a_dims {
        for seed_idx in 0..p1a_seeds_per_dim {
            let (rows, rhs, x_true) = generate_full_rank_gf2_system(n, &mut rng_p1a);
            let t0 = Instant::now();
            let (sol, row_ops, bit_ops) = solve_gf2_xorsat(n, &rows, rhs);
            let wall_us = t0.elapsed().as_micros() as u64;
            let ok = sol == Some(x_true) && verify_gf2_solution(&rows, rhs, x_true);
            assert!(ok, "Panel 1A GF(2) XOR-SAT failed for n={n}, seed={seed_idx}");
            p1a_verified += 1;
            p1a_xs_n.push(n as f64);
            p1a_xs_log2n.push((n as f64).log2());
            p1a_ys_log2ops.push((bit_ops as f64).log2());
            p1a_rows_json.push(format!(
                "{{\"n\":{},\"seed_idx\":{},\"verified\":true,\"row_ops\":{},\"bit_ops\":{},\"wall_us\":{}}}",
                n, seed_idx, row_ops, bit_ops, wall_us
            ));
        }
    }
    let p1a_ols_vs_n = ols_fit(&p1a_xs_n, &p1a_ys_log2ops);
    let p1a_ols_vs_log2n = ols_fit(&p1a_xs_log2n, &p1a_ys_log2ops);
    let t_p1a = total_t0.elapsed().as_millis();

    // ========================================================================
    // PANEL 1B: Positive Control A2 — Exact Tiny Tseitin EC-DLP (16 curves, 4..7b)
    // ========================================================================
    let mut rng_p1b = SplitMix64::new(202612259812);
    let p1b_bits = [4usize, 4, 4, 4, 5, 5, 5, 5, 6, 6, 6, 6, 7, 7, 7, 7];
    let mut p1b_used = Vec::new();
    let mut p1b_rows_json = Vec::new();
    let mut p1b_verified = 0usize;
    let mut p1b_exhaustive_checks = 0usize;
    let mut p1b_exhaustive_passed = 0usize;

    for (idx, &bits) in p1b_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_p1b, &mut p1b_used);
        let k_true = 1 + rng_p1b.gen_range(curve.order - 1);
        let q = curve.scalar_mul(k_true, curve.gen);
        let cnf = build_ec_scalarmul_cnf(&curve, q);

        // Exhaustive gate-by-gate forward parity on all k in 1..N-1 for b in {4, 5}
        if bits <= 5 {
            for k_test in 1..curve.order {
                let q_test = curve.scalar_mul(k_test, curve.gen);
                let cnf_t = build_ec_scalarmul_cnf(&curve, q_test);
                let units: Vec<(u32, bool)> = cnf_t
                    .key_vars
                    .iter()
                    .enumerate()
                    .map(|(bi, &kv)| (kv, ((k_test >> bi) & 1) == 1))
                    .collect();
                let mut fwd = CdclSolver::from_cnf(&cnf_t, &units);
                let st_f = fwd.solve(DecisionMode::KeyFirst, Some(1));
                p1b_exhaustive_checks += 1;
                if matches!(st_f.outcome, SolveOutcome::Sat(_)) && st_f.conflicts == 0 {
                    p1b_exhaustive_passed += 1;
                }
            }
        }

        let mut solver = CdclSolver::from_cnf(&cnf, &[]);
        let st = solver.solve(DecisionMode::KeyFirst, None);
        let SolveOutcome::Sat(ref model) = st.outcome else {
            panic!("Panel 1B tiny Tseitin EC-DLP failed at idx={idx}, bits={bits}");
        };
        let k_rec = extract_key_from_model(&cnf.key_vars, model);
        let ok = verify_cnf_model(&cnf, model)
            && k_rec == k_true
            && curve.scalar_mul(k_rec, curve.gen) == q;
        assert!(ok, "Panel 1B verification failed");
        p1b_verified += 1;

        p1b_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"k_true\":{},\"k_rec\":{},\"verified\":true,\"vars\":{},\"clauses\":{},\"conflicts\":{},\"decisions\":{},\"root_forced_k_bits\":{},\"wall_us\":{}}}",
            idx, bits, curve.p, curve.order, k_true, k_rec, cnf.num_vars, cnf.num_clauses(),
            st.conflicts, st.decisions, st.root_forced_k_bits, st.wall_us
        ));
    }

    // ========================================================================
    // PANEL 2: Positive Control B — Partial-Bit / Leaky-Bits Tseitin-CDCL Collapse
    // ========================================================================
    let mut rng_p2 = SplitMix64::new(202612259821);
    let p2_bits = [
        8usize, 8, 8, 8, 8,
        9, 9, 9, 9, 9,
        10, 10, 10, 10, 10,
        11, 11, 11, 11, 11,
        12, 12, 12, 12,
    ];
    let p2_r_vals = [2usize, 3, 4];
    let mut p2_used = Vec::new();
    let mut p2_rows_json = Vec::new();
    let mut p2_verified = 0usize;
    let mut p2_within_2r = 0usize;
    let mut p2_xs_by_r: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut p2_ys_by_r: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut p2_sum_conf_by_r = [0u64; 3];
    let mut p2_max_conf_by_r = [0u64; 3];

    for (cidx, &bits) in p2_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_p2, &mut p2_used);
        let k_true = 1 + rng_p2.gen_range(curve.order - 1);
        let q = curve.scalar_mul(k_true, curve.gen);
        let cnf = build_ec_scalarmul_cnf(&curve, q);

        for (ri, &r_unk) in p2_r_vals.iter().enumerate() {
            // Supply the top (b - r_unk) bits of k as exact unit clauses; leave lowest r_unk bits unknown
            let mut units = Vec::with_capacity(bits - r_unk);
            for bit_i in r_unk..bits {
                units.push((cnf.key_vars[bit_i], ((k_true >> bit_i) & 1) == 1));
            }
            let mut solver = CdclSolver::from_cnf(&cnf, &units);
            let st = solver.solve(DecisionMode::KeyFirst, None);
            let SolveOutcome::Sat(ref model) = st.outcome else {
                panic!("Panel 2 leaky solve failed at cidx={cidx}, bits={bits}, r={r_unk}");
            };
            let k_rec = extract_key_from_model(&cnf.key_vars, model);
            let ok = verify_cnf_model(&cnf, model)
                && k_rec == k_true
                && curve.scalar_mul(k_rec, curve.gen) == q;
            assert!(ok);
            p2_verified += 1;
            let bound = 1u64 << r_unk;
            if st.conflicts <= bound {
                p2_within_2r += 1;
            }
            p2_sum_conf_by_r[ri] += st.conflicts;
            if st.conflicts > p2_max_conf_by_r[ri] {
                p2_max_conf_by_r[ri] = st.conflicts;
            }
            p2_xs_by_r[ri].push((curve.order as f64).log2());
            // Use log2(conflicts + 1) to stay finite when conflicts == 0
            p2_ys_by_r[ri].push(((st.conflicts + 1) as f64).log2());

            p2_rows_json.push(format!(
                "{{\"curve_idx\":{},\"bits\":{},\"order\":{},\"r_unknown\":{},\"verified\":true,\"vars\":{},\"clauses\":{},\"conflicts\":{},\"bound_2r\":{},\"wall_us\":{}}}",
                cidx, bits, curve.order, r_unk, cnf.num_vars, cnf.num_clauses(), st.conflicts, bound, st.wall_us
            ));
        }
    }
    let p2_ols_r2 = ols_fit(&p2_xs_by_r[0], &p2_ys_by_r[0]);
    let p2_ols_r3 = ols_fit(&p2_xs_by_r[1], &p2_ys_by_r[1]);
    let p2_ols_r4 = ols_fit(&p2_xs_by_r[2], &p2_ys_by_r[2]);
    let t_p2 = total_t0.elapsed().as_millis();

    // ========================================================================
    // PANEL 3A: Cold Tseitin CNF Size, Zero-Propagation & Exponential CDCL Wall
    // ========================================================================
    let mut rng_p3a = SplitMix64::new(202612259831);
    let p3a_exact_bits = [
        4usize, 4, 4,
        5, 5, 5,
        6, 6, 6,
        7, 7, 7,
        8, 8, 8,
        9, 9, 9,
        10, 10, 10,
    ];
    let p3a_capped_bits = [11usize, 11, 11, 12, 12, 12];
    let p3a_cap = 300u64;
    let mut p3a_used = Vec::new();
    let mut p3a_exact_json = Vec::new();
    let mut p3a_capped_json = Vec::new();
    let mut p3a_vsids_json = Vec::new();

    let mut p3a_xs_log2n = Vec::new();
    let mut p3a_ys_log2conf = Vec::new();
    let mut p3a_ys_log2dec = Vec::new();
    let mut p3a_ys_log2cvisits = Vec::new();
    let mut p3a_xs_log2b = Vec::new();
    let mut p3a_ys_log2vars = Vec::new();
    let mut p3a_ys_log2clauses = Vec::new();

    let mut p3a_total_forced_k_bits = 0usize;
    let mut p3a_total_k_bits = 0usize;
    let mut p3a_exact_verified = 0usize;
    let mut p3a_capped_solved = 0usize;
    let mut p3a_sum_cv_ratio = 0.0f64;

    for (idx, &bits) in p3a_exact_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_p3a, &mut p3a_used);
        // Sample non-trivial cold k across full range [1, N-1]
        let k_true = 1 + rng_p3a.gen_range(curve.order - 1);
        let q = curve.scalar_mul(k_true, curve.gen);
        let cnf = build_ec_scalarmul_cnf(&curve, q);

        let mut solver = CdclSolver::from_cnf(&cnf, &[]);
        let st = solver.solve(DecisionMode::KeyFirst, None);
        let SolveOutcome::Sat(ref model) = st.outcome else {
            panic!("Panel 3A exact solve failed at idx={idx}, bits={bits}");
        };
        let k_rec = extract_key_from_model(&cnf.key_vars, model);
        assert!(verify_cnf_model(&cnf, model) && k_rec == k_true && curve.scalar_mul(k_rec, curve.gen) == q);
        p3a_exact_verified += 1;
        p3a_total_forced_k_bits += st.root_forced_k_bits;
        p3a_total_k_bits += bits;

        let cv_ratio = (cnf.num_clauses() as f64) / (cnf.num_vars as f64);
        p3a_sum_cv_ratio += cv_ratio;
        let mean_learned_len = if st.learned_clauses > 0 {
            (st.sum_learned_len as f64) / (st.learned_clauses as f64)
        } else {
            0.0
        };

        p3a_xs_log2n.push((curve.order as f64).log2());
        p3a_ys_log2conf.push(((st.conflicts.max(1)) as f64).log2());
        p3a_ys_log2dec.push(((st.decisions.max(1)) as f64).log2());
        p3a_ys_log2cvisits.push(((st.clause_visits.max(1)) as f64).log2());
        p3a_xs_log2b.push((bits as f64).log2());
        p3a_ys_log2vars.push((cnf.num_vars as f64).log2());
        p3a_ys_log2clauses.push((cnf.num_clauses() as f64).log2());

        p3a_exact_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"k_true\":{},\"verified\":true,\"vars\":{},\"clauses\":{},\"cv_ratio\":{},\"gates\":{},\"root_forced_vars\":{},\"root_forced_k_bits\":{},\"conflicts\":{},\"decisions\":{},\"propagations\":{},\"clause_visits\":{},\"mean_learned_len\":{},\"wall_us\":{}}}",
            idx, bits, curve.p, curve.order, k_true, cnf.num_vars, cnf.num_clauses(),
            fmt_f64(cv_ratio), cnf.gate_count, st.root_forced_vars, st.root_forced_k_bits,
            st.conflicts, st.decisions, st.propagations, st.clause_visits,
            fmt_f64(mean_learned_len), st.wall_us
        ));

        // Steel-man cross-check: PureVsids on first curve at b=4,5,6 (capped at 2000 conflicts)
        if bits <= 6 && idx % 3 == 0 {
            let mut vsids_solver = CdclSolver::from_cnf(&cnf, &[]);
            let st_v = vsids_solver.solve(DecisionMode::PureVsids, Some(2000));
            let vsids_solved = matches!(st_v.outcome, SolveOutcome::Sat(_));
            p3a_vsids_json.push(format!(
                "{{\"bits\":{},\"order\":{},\"key_first_conflicts\":{},\"pure_vsids_conflicts\":{},\"pure_vsids_solved\":{},\"pure_vsids_wall_us\":{}}}",
                bits, curve.order, st.conflicts, st_v.conflicts, vsids_solved, st_v.wall_us
            ));
        }
    }

    for (idx, &bits) in p3a_capped_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_p3a, &mut p3a_used);
        let k_true = 1 + rng_p3a.gen_range(curve.order - 1);
        let q = curve.scalar_mul(k_true, curve.gen);
        let cnf = build_ec_scalarmul_cnf(&curve, q);

        let mut solver = CdclSolver::from_cnf(&cnf, &[]);
        let st = solver.solve(DecisionMode::KeyFirst, Some(p3a_cap));
        let solved = matches!(st.outcome, SolveOutcome::Sat(_));
        if solved {
            p3a_capped_solved += 1;
        }
        p3a_total_forced_k_bits += st.root_forced_k_bits;
        p3a_total_k_bits += bits;

        let cv_ratio = (cnf.num_clauses() as f64) / (cnf.num_vars as f64);
        p3a_xs_log2b.push((bits as f64).log2());
        p3a_ys_log2vars.push((cnf.num_vars as f64).log2());
        p3a_ys_log2clauses.push((cnf.num_clauses() as f64).log2());

        p3a_capped_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"vars\":{},\"clauses\":{},\"cv_ratio\":{},\"root_forced_k_bits\":{},\"conflict_cap\":{},\"conflicts\":{},\"decisions\":{},\"clause_visits\":{},\"solved\":{},\"censored\":{},\"wall_us\":{}}}",
            idx, bits, curve.p, curve.order, cnf.num_vars, cnf.num_clauses(),
            fmt_f64(cv_ratio), st.root_forced_k_bits, p3a_cap, st.conflicts, st.decisions,
            st.clause_visits, solved, !solved, st.wall_us
        ));
    }

    let p3a_ols_conf = ols_fit(&p3a_xs_log2n, &p3a_ys_log2conf);
    let p3a_ols_dec = ols_fit(&p3a_xs_log2n, &p3a_ys_log2dec);
    let p3a_ols_cvisits = ols_fit(&p3a_xs_log2n, &p3a_ys_log2cvisits);
    let p3a_ols_vars_vs_b = ols_fit(&p3a_xs_log2b, &p3a_ys_log2vars);
    let p3a_ols_clauses_vs_b = ols_fit(&p3a_xs_log2b, &p3a_ys_log2clauses);
    let p3a_mean_cv_ratio = p3a_sum_cv_ratio / (p3a_exact_bits.len() as f64);
    let t_p3a = total_t0.elapsed().as_millis();

    // ========================================================================
    // PANEL 3B: Cold Boolean ANF / Walsh-Hadamard & Pairwise Correlation Wall
    //           (28 cold curves 12..18b x 1,000 targets = 28,000 targets)
    // ========================================================================
    let mut rng_p3b = SplitMix64::new(202612259832);
    let mut rng_ctrl = SplitMix64::new(202612259833);
    let p3b_bits = [
        12usize, 12, 12, 12,
        13, 13, 13, 13,
        14, 14, 14, 14,
        15, 15, 15, 15,
        16, 16, 16, 16,
        17, 17, 17, 17,
        18, 18, 18, 18,
    ];
    let targets_per_curve = 1000usize;
    let bonf_alpha = 0.01f64;
    let mut p3b_used = Vec::new();
    let mut p3b_curves = Vec::with_capacity(p3b_bits.len());

    let mut p3b_cold_rows = Vec::new();
    let mut p3b_ctrl_rows = Vec::new();
    let mut p3b_total_tests_all_curves = 0usize;
    let mut cold_audits = Vec::new();
    let mut ctrl_audits = Vec::new();

    for &bits in &p3b_bits {
        let curve = generate_prime_order_curve(bits, &mut rng_p3b, &mut p3b_used);
        let mut samples = Vec::with_capacity(targets_per_curve);
        for _ in 0..targets_per_curve {
            let k = 1 + rng_p3b.gen_range(curve.order - 1);
            let q = curve.scalar_mul(k, curve.gen);
            samples.push((k, q.x, q.y));
        }
        let audit = audit_bit_correlations(bits, &samples, bonf_alpha);
        p3b_total_tests_all_curves += audit.total_tests;
        cold_audits.push(audit);

        // Matched GF(2) shift-XOR affine positive control
        let cx = rng_ctrl.next_u64();
        let cy = rng_ctrl.next_u64();
        let mut ctrl_samples = Vec::with_capacity(targets_per_curve);
        for _ in 0..targets_per_curve {
            let k = 1 + rng_ctrl.gen_range(curve.order - 1);
            let (x, y) = eval_shift_xor_control(k, bits, cx, cy);
            ctrl_samples.push((k, x, y));
        }
        let ctrl_audit = audit_bit_correlations(bits, &ctrl_samples, bonf_alpha);
        ctrl_audits.push(ctrl_audit);

        p3b_curves.push(curve);
    }

    let z_crit_global = bonferroni_z_crit(bonf_alpha, p3b_total_tests_all_curves);
    let mut cold_global_sig_curves = 0usize;
    let mut cold_curve_sig_curves = 0usize;
    let mut ctrl_global_sig_curves = 0usize;
    let mut cold_max_z_global = 0.0f64;
    let mut cold_mean_mi_bc_sum = 0.0f64;
    let mut cold_max_mi_bc = f64::NEG_INFINITY;
    let mut cold_max_auc_diff = 0.0f64;
    let mut cold_sum_max_auc_diff = 0.0f64;
    let mut cold_mean_lsb_auc_diff = 0.0f64;
    let mut ctrl_min_z_global = f64::INFINITY;
    let mut ctrl_mean_max_mi_bc = 0.0f64;
    let mut ctrl_mean_auc_diff = 0.0f64;

    for (idx, (ca, la)) in cold_audits.iter().zip(ctrl_audits.iter()).enumerate() {
        let curve = &p3b_curves[idx];
        let cold_global_hit = ca.max_z_overall >= z_crit_global;
        let ctrl_global_hit = la.max_z_overall >= z_crit_global;
        if cold_global_hit {
            cold_global_sig_curves += 1;
        }
        if ca.bonferroni_hits_curve > 0 {
            cold_curve_sig_curves += 1;
        }
        if ctrl_global_hit {
            ctrl_global_sig_curves += 1;
        }
        if ca.max_z_overall > cold_max_z_global {
            cold_max_z_global = ca.max_z_overall;
        }
        cold_mean_mi_bc_sum += ca.mean_mi_bc;
        if ca.max_mi_bc > cold_max_mi_bc {
            cold_max_mi_bc = ca.max_mi_bc;
        }
        if ca.max_abs_auc_minus_half > cold_max_auc_diff {
            cold_max_auc_diff = ca.max_abs_auc_minus_half;
        }
        cold_sum_max_auc_diff += ca.max_abs_auc_minus_half;
        cold_mean_lsb_auc_diff += ca.lsb_abs_auc_minus_half;

        if la.max_z_overall < ctrl_min_z_global {
            ctrl_min_z_global = la.max_z_overall;
        }
        ctrl_mean_max_mi_bc += la.max_mi_bc;
        ctrl_mean_auc_diff += la.max_abs_auc_minus_half;

        p3b_cold_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"total_tests\":{},\"max_z_deg1\":{},\"max_z_deg2_and\":{},\"max_z_deg2_xor\":{},\"max_z_overall\":{},\"global_bonf_hit\":{},\"mean_mi_bc\":{},\"max_mi_bc\":{},\"max_abs_auc_minus_half\":{},\"lsb_abs_auc_minus_half\":{}}}",
            idx, curve.p_bits, curve.p, curve.order, ca.total_tests,
            fmt_f64(ca.max_z_deg1), fmt_f64(ca.max_z_deg2_and), fmt_f64(ca.max_z_deg2_xor),
            fmt_f64(ca.max_z_overall), cold_global_hit, fmt_f64(ca.mean_mi_bc),
            fmt_f64(ca.max_mi_bc), fmt_f64(ca.max_abs_auc_minus_half), fmt_f64(ca.lsb_abs_auc_minus_half)
        ));
        p3b_ctrl_rows.push(format!(
            "{{\"idx\":{},\"bits\":{},\"max_z_deg1\":{},\"max_z_deg2_xor\":{},\"max_z_overall\":{},\"global_bonf_hit\":{},\"max_mi_bc\":{},\"max_abs_auc_minus_half\":{}}}",
            idx, curve.p_bits, fmt_f64(la.max_z_deg1), fmt_f64(la.max_z_deg2_xor),
            fmt_f64(la.max_z_overall), ctrl_global_hit, fmt_f64(la.max_mi_bc),
            fmt_f64(la.max_abs_auc_minus_half)
        ));
    }
    let n_p3b = p3b_curves.len() as f64;
    let cold_mean_mi_bc = cold_mean_mi_bc_sum / n_p3b;
    let cold_mean_max_auc_diff = cold_sum_max_auc_diff / n_p3b;
    cold_mean_lsb_auc_diff /= n_p3b;
    ctrl_mean_max_mi_bc /= n_p3b;
    ctrl_mean_auc_diff /= n_p3b;
    let t_p3b = total_t0.elapsed().as_millis();

    // ========================================================================
    // PANEL 4: E2E Head-to-Head — W=16 Negation Pollard Rho vs Tseitin-CDCL
    // ========================================================================
    let mut rng_p4_t = SplitMix64::new(202612259841);
    let mut rng_p4_w = SplitMix64::new(202612259842);
    let rho_targets_per_curve = 4usize;
    let mut p4_rows_json = Vec::new();
    let mut p4_rho_verified = 0usize;
    let mut p4_rho_max_bytes = 0usize;
    let mut p4_cdcl_solved = 0usize;
    let mut p4_cdcl_forced_k_bits = 0usize;

    let mut p4_xs_log2n = Vec::new();
    let mut p4_ys_log2rho_steps = Vec::new();
    let mut p4_bits18_rho_steps = Vec::new();
    let mut p4_bits18_cdcl_vars = Vec::new();
    let mut p4_bits18_cdcl_clauses = Vec::new();
    let mut p4_bits18_cdcl_cvisits_per_conf = Vec::new();

    for (idx, curve) in p3b_curves.iter().enumerate() {
        let mut step_sum = 0u64;
        let mut wall_sum = 0u64;
        let mut restart_sum = 0u64;
        let mut first_target_q = curve.gen;

        for ti in 0..rho_targets_per_curve {
            let k_true = 1 + rng_p4_t.gen_range(curve.order - 1);
            let q = curve.scalar_mul(k_true, curve.gen);
            if ti == 0 {
                first_target_q = q;
            }
            let res = pollard_rho_negation_w16(curve, q, &mut rng_p4_w);
            assert!(res.verified && res.k_recovered == k_true);
            p4_rho_verified += 1;
            step_sum += res.steps;
            wall_sum += res.wall_us;
            restart_sum += res.restarts;
            if res.peak_bytes > p4_rho_max_bytes {
                p4_rho_max_bytes = res.peak_bytes;
            }
        }
        let mean_rho_steps = (step_sum as f64) / (rho_targets_per_curve as f64);
        let mean_rho_wall_us = (wall_sum as f64) / (rho_targets_per_curve as f64);
        let rho_theory = (std::f64::consts::PI * (curve.order as f64) / 4.0).sqrt();

        p4_xs_log2n.push((curve.order as f64).log2());
        p4_ys_log2rho_steps.push(mean_rho_steps.log2());

        // Head-to-head Tseitin-CDCL probe on target 0 with deterministic budget
        let cdcl_budget = match curve.p_bits {
            12 | 13 => 128u64,
            14 | 15 => 64u64,
            _ => 32u64,
        };
        let cnf = build_ec_scalarmul_cnf(curve, first_target_q);
        let mut solver = CdclSolver::from_cnf(&cnf, &[]);
        let st = solver.solve(DecisionMode::KeyFirst, Some(cdcl_budget));
        let solved = matches!(st.outcome, SolveOutcome::Sat(_));
        if solved {
            p4_cdcl_solved += 1;
        }
        p4_cdcl_forced_k_bits += st.root_forced_k_bits;

        if curve.p_bits == 18 {
            p4_bits18_rho_steps.push(mean_rho_steps);
            p4_bits18_cdcl_vars.push(cnf.num_vars as f64);
            p4_bits18_cdcl_clauses.push(cnf.num_clauses() as f64);
            p4_bits18_cdcl_cvisits_per_conf.push(
                (st.clause_visits as f64) / (st.conflicts.max(1) as f64),
            );
        }

        p4_rows_json.push(format!(
            "{{\"idx\":{},\"bits\":{},\"p\":{},\"order\":{},\"rho_mean_steps\":{},\"rho_theory\":{},\"rho_ratio\":{},\"rho_mean_wall_us\":{},\"rho_restarts\":{},\"rho_peak_bytes\":{},\"cdcl_vars\":{},\"cdcl_clauses\":{},\"cdcl_budget\":{},\"cdcl_conflicts\":{},\"cdcl_clause_visits\":{},\"cdcl_root_forced_k_bits\":{},\"cdcl_solved\":{},\"cdcl_wall_us\":{}}}",
            idx, curve.p_bits, curve.p, curve.order,
            fmt_f64(mean_rho_steps), fmt_f64(rho_theory), fmt_f64(mean_rho_steps / rho_theory),
            fmt_f64(mean_rho_wall_us), restart_sum, p4_rho_max_bytes,
            cnf.num_vars, cnf.num_clauses(), cdcl_budget, st.conflicts, st.clause_visits,
            st.root_forced_k_bits, solved, st.wall_us
        ));
    }

    let p4_ols_rho_steps = ols_fit(&p4_xs_log2n, &p4_ys_log2rho_steps);

    // Extrapolated CDCL vs Pollard rho gap at 18b and 256b (secp256k1) from Panel 3A exact OLS
    let mean_18_rho = p4_bits18_rho_steps.iter().sum::<f64>() / (p4_bits18_rho_steps.len() as f64);
    let mean_18_vars = p4_bits18_cdcl_vars.iter().sum::<f64>() / (p4_bits18_cdcl_vars.len() as f64);
    let mean_18_clauses = p4_bits18_cdcl_clauses.iter().sum::<f64>() / (p4_bits18_cdcl_clauses.len() as f64);
    let mean_18_cvpc = p4_bits18_cdcl_cvisits_per_conf.iter().sum::<f64>() / (p4_bits18_cdcl_cvisits_per_conf.len() as f64);

    let proj_log2_conf_18b = p3a_ols_conf.intercept + p3a_ols_conf.slope * 18.0;
    let proj_conf_18b = 2.0f64.powf(proj_log2_conf_18b);
    let proj_conf_over_rho_18b = proj_conf_18b / mean_18_rho;
    let proj_cvisits_18b = proj_conf_18b * mean_18_cvpc;

    let proj_log2_conf_256b = p3a_ols_conf.intercept + p3a_ols_conf.slope * 256.0;
    let proj_log2_vars_256b = p3a_ols_vars_vs_b.intercept + p3a_ols_vars_vs_b.slope * 256.0f64.log2();
    let proj_log2_clauses_256b = p3a_ols_clauses_vs_b.intercept + p3a_ols_clauses_vs_b.slope * 256.0f64.log2();
    let proj_log2_rho_256b = 128.0 + (std::f64::consts::PI / 4.0).sqrt().log2();
    let proj_log2_gap_256b = proj_log2_conf_256b - proj_log2_rho_256b;

    let total_wall_ms = total_t0.elapsed().as_millis() as u64;

    // Emit complete deterministic JSON report
    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-SAT-CDCL-TSEITIN-ALGEBRAIC-DEGREE-EC-SCALARMUL-20261225\",\n",
            "  \"experiment_id\": \"EXP-PSAT-001\",\n",
            "  \"total_wall_ms\": {},\n",
            "  \"panel1a_summary\": {{\n",
            "    \"total_systems\": 48,\n",
            "    \"verified_systems\": {},\n",
            "    \"ols_log2ops_vs_n\": {},\n",
            "    \"ols_log2ops_vs_log2n\": {}\n",
            "  }},\n",
            "  \"panel1a_rows\": [{}],\n",
            "  \"panel1b_summary\": {{\n",
            "    \"total_curves\": 16,\n",
            "    \"verified_solves\": {},\n",
            "    \"exhaustive_4b5b_checks\": {},\n",
            "    \"exhaustive_4b5b_passed\": {}\n",
            "  }},\n",
            "  \"panel1b_rows\": [{}],\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": 24,\n",
            "    \"total_solves\": 72,\n",
            "    \"verified_solves\": {},\n",
            "    \"within_2r_bound\": {},\n",
            "    \"mean_conflicts_r2\": {},\n",
            "    \"mean_conflicts_r3\": {},\n",
            "    \"mean_conflicts_r4\": {},\n",
            "    \"max_conflicts_r2\": {},\n",
            "    \"max_conflicts_r3\": {},\n",
            "    \"max_conflicts_r4\": {},\n",
            "    \"ols_r2\": {},\n",
            "    \"ols_r3\": {},\n",
            "    \"ols_r4\": {}\n",
            "  }},\n",
            "  \"panel2_rows\": [{}],\n",
            "  \"panel3a_summary\": {{\n",
            "    \"exact_curves\": 21,\n",
            "    \"exact_verified\": {},\n",
            "    \"capped_curves\": 6,\n",
            "    \"capped_conflict_budget\": {},\n",
            "    \"capped_solved\": {},\n",
            "    \"total_k_bits\": {},\n",
            "    \"total_root_forced_k_bits\": {},\n",
            "    \"mean_cv_ratio\": {},\n",
            "    \"ols_log2conf_vs_log2n\": {},\n",
            "    \"ols_log2dec_vs_log2n\": {},\n",
            "    \"ols_log2cvisits_vs_log2n\": {},\n",
            "    \"ols_log2vars_vs_log2b\": {},\n",
            "    \"ols_log2clauses_vs_log2b\": {}\n",
            "  }},\n",
            "  \"panel3a_exact_rows\": [{}],\n",
            "  \"panel3a_capped_rows\": [{}],\n",
            "  \"panel3a_vsids_crosscheck\": [{}],\n",
            "  \"panel3b_summary\": {{\n",
            "    \"total_curves\": 28,\n",
            "    \"targets_per_curve\": 1000,\n",
            "    \"total_cold_targets\": 28000,\n",
            "    \"total_tests_all_curves\": {},\n",
            "    \"bonferroni_alpha\": 0.01,\n",
            "    \"z_crit_global\": {},\n",
            "    \"cold_global_bonf_sig_curves\": {},\n",
            "    \"cold_curve_bonf_sig_curves\": {},\n",
            "    \"cold_max_z_global\": {},\n",
            "    \"cold_mean_mi_bc\": {},\n",
            "    \"cold_max_mi_bc\": {},\n",
            "    \"cold_max_abs_auc_minus_half\": {},\n",
            "    \"cold_mean_max_abs_auc_minus_half\": {},\n",
            "    \"cold_mean_lsb_abs_auc_minus_half\": {},\n",
            "    \"ctrl_global_bonf_sig_curves\": {},\n",
            "    \"ctrl_min_z_global\": {},\n",
            "    \"ctrl_mean_max_mi_bc\": {},\n",
            "    \"ctrl_mean_abs_auc_minus_half\": {}\n",
            "  }},\n",
            "  \"panel3b_cold_rows\": [{}],\n",
            "  \"panel3b_ctrl_rows\": [{}],\n",
            "  \"panel4_summary\": {{\n",
            "    \"total_curves\": 28,\n",
            "    \"rho_total_targets\": 112,\n",
            "    \"rho_verified_solves\": {},\n",
            "    \"rho_max_peak_bytes\": {},\n",
            "    \"rho_ols_log2steps_vs_log2n\": {},\n",
            "    \"cdcl_cold_12_18b_solved\": {},\n",
            "    \"cdcl_cold_12_18b_root_forced_k_bits\": {},\n",
            "    \"bits18_mean_rho_steps\": {},\n",
            "    \"bits18_mean_cdcl_vars\": {},\n",
            "    \"bits18_mean_cdcl_clauses\": {},\n",
            "    \"bits18_proj_cdcl_conflicts\": {},\n",
            "    \"bits18_proj_conf_over_rho\": {},\n",
            "    \"bits18_proj_cdcl_clause_visits\": {},\n",
            "    \"secp256k1_proj_log2_vars\": {},\n",
            "    \"secp256k1_proj_log2_clauses\": {},\n",
            "    \"secp256k1_proj_log2_conflicts\": {},\n",
            "    \"secp256k1_rho_log2_steps\": {},\n",
            "    \"secp256k1_proj_log2_gap_over_rho\": {}\n",
            "  }},\n",
            "  \"panel4_rows\": [{}]\n",
            "}}\n"
        ),
        total_wall_ms,
        p1a_verified,
        fmt_ols(&p1a_ols_vs_n),
        fmt_ols(&p1a_ols_vs_log2n),
        p1a_rows_json.join(","),
        p1b_verified,
        p1b_exhaustive_checks,
        p1b_exhaustive_passed,
        p1b_rows_json.join(","),
        p2_verified,
        p2_within_2r,
        fmt_f64((p2_sum_conf_by_r[0] as f64) / 24.0),
        fmt_f64((p2_sum_conf_by_r[1] as f64) / 24.0),
        fmt_f64((p2_sum_conf_by_r[2] as f64) / 24.0),
        p2_max_conf_by_r[0],
        p2_max_conf_by_r[1],
        p2_max_conf_by_r[2],
        fmt_ols(&p2_ols_r2),
        fmt_ols(&p2_ols_r3),
        fmt_ols(&p2_ols_r4),
        p2_rows_json.join(","),
        p3a_exact_verified,
        p3a_cap,
        p3a_capped_solved,
        p3a_total_k_bits,
        p3a_total_forced_k_bits,
        fmt_f64(p3a_mean_cv_ratio),
        fmt_ols(&p3a_ols_conf),
        fmt_ols(&p3a_ols_dec),
        fmt_ols(&p3a_ols_cvisits),
        fmt_ols(&p3a_ols_vars_vs_b),
        fmt_ols(&p3a_ols_clauses_vs_b),
        p3a_exact_json.join(","),
        p3a_capped_json.join(","),
        p3a_vsids_json.join(","),
        p3b_total_tests_all_curves,
        fmt_f64(z_crit_global),
        cold_global_sig_curves,
        cold_curve_sig_curves,
        fmt_f64(cold_max_z_global),
        fmt_f64(cold_mean_mi_bc),
        fmt_f64(cold_max_mi_bc),
        fmt_f64(cold_max_auc_diff),
        fmt_f64(cold_mean_max_auc_diff),
        fmt_f64(cold_mean_lsb_auc_diff),
        ctrl_global_sig_curves,
        fmt_f64(ctrl_min_z_global),
        fmt_f64(ctrl_mean_max_mi_bc),
        fmt_f64(ctrl_mean_auc_diff),
        p3b_cold_rows.join(","),
        p3b_ctrl_rows.join(","),
        p4_rho_verified,
        p4_rho_max_bytes,
        fmt_ols(&p4_ols_rho_steps),
        p4_cdcl_solved,
        p4_cdcl_forced_k_bits,
        fmt_f64(mean_18_rho),
        fmt_f64(mean_18_vars),
        fmt_f64(mean_18_clauses),
        fmt_f64(proj_conf_18b),
        fmt_f64(proj_conf_over_rho_18b),
        fmt_f64(proj_cvisits_18b),
        fmt_f64(proj_log2_vars_256b),
        fmt_f64(proj_log2_clauses_256b),
        fmt_f64(proj_log2_conf_256b),
        fmt_f64(proj_log2_rho_256b),
        fmt_f64(proj_log2_gap_256b),
        p4_rows_json.join(","),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write JSON output");
    eprintln!(
        "Panel timings (ms cumulative): P1A={} P2={} P3A={} P3B={} Total={}",
        t_p1a, t_p2, t_p3a, t_p3b, total_wall_ms
    );
    eprintln!(
        "Wave 98D complete in {} ms: P1A {}/48 (slope_n={:.4}), P1B {}/16, P2 {}/72, P3A {}/21 exact (conf_slope={:.4}, forced_k={}), P3B {}/28 cold vs {}/28 ctrl, P4 rho {}/112 (slope={:.4}) vs cdcl {}/28",
        total_wall_ms,
        p1a_verified, p1a_ols_vs_n.slope,
        p1b_verified,
        p2_verified,
        p3a_exact_verified, p3a_ols_conf.slope, p3a_total_forced_k_bits,
        cold_global_sig_curves, ctrl_global_sig_curves,
        p4_rho_verified, p4_ols_rho_steps.slope, p4_cdcl_solved
    );
}
