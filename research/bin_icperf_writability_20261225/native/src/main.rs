#![forbid(unsafe_code)]

//! Main driver for EXP-ICPERF-WRITABILITY-001 (LEAD-ICP-icperf-writability-boundary).
//! Zero external dependencies; deterministic replay from frozen SEEDS.json.

mod anf;
mod cost_model;
mod gf2n;

use anf::{
    build_chained_s3_anf, build_unchained_semaev_anf, read_vm_hwm_kib,
    run_non_boolean_frob_positive_controls, ChainTopology,
};
use cost_model::{price_deployed_cell, sweep_prime_crossovers, CostMetric};
use gf2n::Gf2n;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

struct CliArgs {
    seeds_path: PathBuf,
    out_dir: PathBuf,
}

fn parse_args() -> CliArgs {
    let mut args = std::env::args().skip(1);
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_dir: Option<PathBuf> = None;
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--seeds" => seeds_path = args.next().map(PathBuf::from),
            "--out" => out_dir = args.next().map(PathBuf::from),
            other => panic!("unknown argument: {other}"),
        }
    }
    CliArgs {
        seeds_path: seeds_path.expect("missing --seeds <path>"),
        out_dir: out_dir.expect("missing --out <dir>"),
    }
}

/// Verify SEEDS.json exists and contains expected frozen schema tag (zero-dep parser check).
fn verify_seeds_file(path: &PathBuf) {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    assert!(
        text.contains("\"experiment_id\": \"EXP-ICPERF-WRITABILITY-001\""),
        "SEEDS.json experiment_id mismatch"
    );
    assert!(
        text.contains("\"transfers_to_prime_field_fp\": false"),
        "SEEDS.json prime-field flag missing"
    );
}

fn main() {
    let start = Instant::now();
    let cli = parse_args();
    verify_seeds_file(&cli.seeds_path);
    fs::create_dir_all(&cli.out_dir).expect("failed to create output dir");

    let seeds: [u64; 3] = [20261225, 20261226, 20261227];
    let prime_fields: [(usize, u64); 6] = [
        (13, 0x201b),
        (17, 0x20009),
        (23, 0x800021),
        (29, 0x2000_0005),
        (37, 0x20_0000_0053),
        (43, 0x800_0000_0059),
    ];
    let cal_fields: [(usize, u64); 5] = [
        (8, 0x11b),
        (9, 0x211),
        (12, 0x1053),
        (15, 0x8003),
        (16, 0x1002b),
    ];

    // Verify all 11 polynomials via Rabin irreducibility test
    for &(n, poly) in prime_fields.iter().chain(cal_fields.iter()) {
        assert!(Gf2n::new(n, poly).is_irreducible());
    }

    // -------------------------------------------------------------------------
    // PANEL 1A: Live Chained S_3 ANF Construction (6 primes x 4 arities x 2 topos x 3 seeds = 144)
    // -------------------------------------------------------------------------
    let p1a_path = cli.out_dir.join("panel1_chained_anf.jsonl");
    let mut p1a_w = BufWriter::new(File::create(&p1a_path).expect("create panel1_chained_anf"));
    let mut chained_discrepancies = 0u64;
    let mut chained_builds = 0u64;
    let mut frob_max_deg_drop = 0u64;
    let mut frob_max_mon_drop = 0u64;
    let mut max_n43_m6_lin_monomials = 0u64;
    let mut max_n43_m6_tree_monomials = 0u64;

    for &(n, poly) in &prime_fields {
        let field = Gf2n::new(n, poly);
        for m in 3..=6 {
            let l = n.div_ceil(m);
            for topo in [ChainTopology::LinearChain, ChainTopology::BalancedTree] {
                for &seed in &seeds {
                    let res = build_chained_s3_anf(field, 1, m, l, topo, seed);
                    chained_builds += 1;
                    if res.discrepancy != 0 {
                        chained_discrepancies += 1;
                    }
                    let d_drop = res.frob_sq_deg_before.abs_diff(res.frob_sq_deg_after) as u64;
                    let m_drop = res
                        .frob_sq_monomials_before
                        .abs_diff(res.frob_sq_monomials_after)
                        .max(
                            res.frob_sq_monomials_before
                                .abs_diff(res.frob_basis_monomials_after),
                        );
                    frob_max_deg_drop = frob_max_deg_drop.max(d_drop);
                    frob_max_mon_drop = frob_max_mon_drop.max(m_drop);
                    if n == 43 && m == 6 && seed == seeds[0] {
                        match topo {
                            ChainTopology::LinearChain => {
                                max_n43_m6_lin_monomials = res.measured_distinct_monomials;
                            }
                            ChainTopology::BalancedTree => {
                                max_n43_m6_tree_monomials = res.measured_distinct_monomials;
                            }
                        }
                    }

                    writeln!(
                        p1a_w,
                        "{{\"n\":{},\"m\":{},\"l\":{},\"seed\":{},\"topology\":\"{}\",\
                        \"n_vars_chain\":{},\"n_vars_unchain\":{},\"n_equations\":{},\
                        \"c_hit\":{},\"measured_distinct_monomials\":{},\
                        \"predicted_distinct_monomials\":{},\"discrepancy\":{},\
                        \"measured_total_terms\":{},\"written_csr_bytes\":{},\
                        \"dense_deg3_bound\":{},\"sparsity_vs_dense_deg3\":{:.6},\
                        \"avg_eq_bit_density\":{:.6},\"max_bool_degree\":{},\
                        \"frob_sq_deg_before\":{},\"frob_sq_deg_after\":{},\
                        \"frob_sq_monomials_before\":{},\"frob_sq_monomials_after\":{},\
                        \"frob_basis_monomials_after\":{},\"peak_rss_kib\":{}}}",
                        res.n,
                        res.m,
                        res.l,
                        res.seed,
                        res.topology,
                        res.n_vars_chain,
                        res.n_vars_unchain,
                        res.n_equations,
                        res.c_hit_cancellations,
                        res.measured_distinct_monomials,
                        res.predicted_distinct_monomials,
                        res.discrepancy,
                        res.measured_total_terms,
                        res.written_csr_bytes,
                        res.dense_deg3_bound,
                        res.sparsity_vs_dense_deg3,
                        res.avg_eq_bit_density,
                        res.max_bool_degree,
                        res.frob_sq_deg_before,
                        res.frob_sq_deg_after,
                        res.frob_sq_monomials_before,
                        res.frob_sq_monomials_after,
                        res.frob_basis_monomials_after,
                        res.peak_rss_kib
                    )
                    .expect("write p1a");
                }
            }
        }
    }
    p1a_w.flush().expect("flush p1a");

    // -------------------------------------------------------------------------
    // PANEL 1B: Live Unchained S_{m+1} ANF via Resultants + Fast Mobius Transform
    // -------------------------------------------------------------------------
    let field_for = |n: usize| -> Gf2n {
        for &(deg, poly) in prime_fields.iter().chain(cal_fields.iter()) {
            if deg == n {
                return Gf2n::new(deg, poly);
            }
        }
        panic!("missing field n={n}");
    };

    let unchained_cells: [(usize, usize, usize, &str); 20] = [
        (8, 2, 4, "ev784_cal"),
        (12, 2, 6, "ev784_cal"),
        (9, 3, 3, "ev784_cal"),
        (12, 3, 4, "ev784_cal"),
        (15, 3, 5, "ev784_cal"),
        (8, 4, 2, "ev784_cal"),
        (12, 4, 3, "ev784_cal"),
        (13, 2, 7, "prime_ladder"),
        (13, 3, 4, "prime_ladder"),
        (13, 4, 3, "prime_ladder"),
        (13, 5, 2, "prime_ladder"),
        (17, 2, 8, "prime_ladder"),
        (17, 3, 5, "prime_ladder"),
        (17, 4, 3, "prime_ladder"),
        (17, 5, 3, "prime_ladder"),
        (23, 3, 5, "prime_ladder"),
        (23, 4, 3, "prime_ladder"),
        (29, 3, 4, "prime_ladder"),
        (37, 3, 4, "prime_ladder"),
        (43, 3, 4, "prime_ladder"),
    ];

    let p1b_path = cli.out_dir.join("panel1_unchained_anf.jsonl");
    let mut p1b_w = BufWriter::new(File::create(&p1b_path).expect("create panel1_unchained_anf"));
    let mut unchained_deg_discrepancies = 0u64;
    let mut unchained_density_min = 1.0f64;
    let mut unchained_density_max = 0.0f64;

    for &(n, m, l, tag) in &unchained_cells {
        let res = build_unchained_semaev_anf(field_for(n), 1, m, l, tag, seeds[0]);
        if res.degree_discrepancy != 0 {
            unchained_deg_discrepancies += 1;
        }
        unchained_density_min = unchained_density_min.min(res.anf_density);
        unchained_density_max = unchained_density_max.max(res.anf_density);
        let d_drop = res
            .frob_sq_deg_before
            .abs_diff(res.frob_sq_deg_after)
            .max(res.frob_sq_deg_before.abs_diff(res.frob_basis_deg_after))
            as u64;
        let m_drop = res
            .frob_sq_monomials_before
            .abs_diff(res.frob_sq_monomials_after)
            .max(
                res.frob_sq_monomials_before
                    .abs_diff(res.frob_basis_monomials_after),
            );
        frob_max_deg_drop = frob_max_deg_drop.max(d_drop);
        frob_max_mon_drop = frob_max_mon_drop.max(m_drop);

        writeln!(
            p1b_w,
            "{{\"n\":{},\"m\":{},\"l\":{},\"tag\":\"{}\",\"n_vars\":{},\"n_equations\":{},\
            \"measured_bool_degree\":{},\"predicted_bool_degree\":{},\"degree_discrepancy\":{},\
            \"measured_distinct_monomials\":{},\"measured_total_terms\":{},\
            \"dense_bound_monomials\":{},\"anf_density\":{:.6},\
            \"frob_sq_deg_before\":{},\"frob_sq_deg_after\":{},\
            \"frob_sq_monomials_before\":{},\"frob_sq_monomials_after\":{},\
            \"frob_basis_deg_after\":{},\"frob_basis_monomials_after\":{}}}",
            res.n,
            res.m,
            res.l,
            res.tag,
            res.n_vars,
            res.n_equations,
            res.measured_bool_degree,
            res.predicted_bool_degree,
            res.degree_discrepancy,
            res.measured_distinct_monomials,
            res.measured_total_terms,
            res.dense_bound_monomials,
            res.anf_density,
            res.frob_sq_deg_before,
            res.frob_sq_deg_after,
            res.frob_sq_monomials_before,
            res.frob_sq_monomials_after,
            res.frob_basis_deg_after,
            res.frob_basis_monomials_after
        )
        .expect("write p1b");
    }
    p1b_w.flush().expect("flush p1b");

    // -------------------------------------------------------------------------
    // PANEL 1C: Frobenius-Even Positive Controls (#3482 non-Boolean ring)
    // -------------------------------------------------------------------------
    let p1c_path = cli.out_dir.join("panel1_frob_control.jsonl");
    let mut p1c_w = BufWriter::new(File::create(&p1c_path).expect("create panel1_frob_control"));
    let pos_controls = run_non_boolean_frob_positive_controls();
    let mut frob_pos_ratio_min = f64::INFINITY;
    let mut frob_pos_mismatches = 0usize;
    for ctrl in &pos_controls {
        frob_pos_ratio_min = frob_pos_ratio_min.min(ctrl.degree_ratio);
        frob_pos_mismatches += ctrl.eval_mismatches;
        writeln!(
            p1c_w,
            "{{\"label\":\"{}\",\"poly_deg_before\":{},\"poly_deg_after\":{},\
            \"degree_ratio\":{:.6},\"eval_points_checked\":{},\"eval_mismatches\":{}}}",
            ctrl.label,
            ctrl.poly_deg_before,
            ctrl.poly_deg_after,
            ctrl.degree_ratio,
            ctrl.eval_points_checked,
            ctrl.eval_mismatches
        )
        .expect("write p1c");
    }
    p1c_w.flush().expect("flush p1c");

    // -------------------------------------------------------------------------
    // PANEL 2A: Deployed-Curve Ladder (8 curves x 5 arities x 3 metrics x frob={true,false})
    // -------------------------------------------------------------------------
    let deployed_curves: [(usize, &str); 8] = [
        (113, "sect113"),
        (127, "M127"),
        (131, "ECC2K-130"),
        (163, "K-163"),
        (233, "B-233"),
        (283, "B-283"),
        (409, "B-409"),
        (571, "B-571"),
    ];
    let ev784_refs: [(usize, usize, f64); 10] = [
        (113, 4, 24.154833911683482),
        (127, 4, 25.581619021241874),
        (127, 3, 24.45720893536206),
        (131, 4, 40.80541043724019),
        (163, 4, 37.44493664096786),
        (233, 4, 6.259217353219398),
        (283, 4, 18.794957757193814),
        (409, 4, -4.924887415016528),
        (571, 4, -38.54314146807151),
        (571, 5, -49.65600229784687),
    ];

    let p2a_path = cli.out_dir.join("panel2_deployed_ladder.jsonl");
    let mut p2a_w = BufWriter::new(File::create(&p2a_path).expect("create panel2_deployed_ladder"));

    let mut ev784_max_err = 0.0f64;
    let mut chain_solve_m0_min_def = f64::INFINITY;
    let mut chain_solve_m1_min_def = f64::INFINITY;
    let mut chain_solve_m2_min_def = f64::INFINITY;
    let mut chain_solve_dreg_m0_min_def = f64::INFINITY;
    let mut chain_write_m0_m5_max_def = f64::NEG_INFINITY;
    let mut chain_max_c_req = 0.0f64;
    let mut ecc2k130_m5_chain_write_def = 0.0f64;
    let mut ecc2k130_m5_chain_solve_dreg = 0.0f64;
    let mut ecc2k130_m5_chain_c_req = 0.0f64;
    let mut b409_m0_best_unchain_def = f64::INFINITY;
    let mut b409_m1_best_unchain_def = f64::INFINITY;
    let mut b571_m2_best_unchain_def = f64::INFINITY;

    for &(n, label) in &deployed_curves {
        for metric in [
            CostMetric::M0TimeOnly,
            CostMetric::M1MeshAt,
            CostMetric::M2TxM,
        ] {
            for use_frob in [true, false] {
                for m in 2..=6 {
                    // Compute exact BigInt D_reg on all primary (use_frob=true) M0/M1/M2 cells
                    let want_dreg = use_frob && m >= 3;
                    let Some(c) = price_deployed_cell(n, label, m, metric, use_frob, want_dreg)
                    else {
                        continue;
                    };

                    if metric == CostMetric::M0TimeOnly && use_frob {
                        for &(rn, rm, ref_def) in &ev784_refs {
                            if rn == n && rm == m {
                                let err = (c.unchain_write_deficit_stream - ref_def).abs();
                                ev784_max_err = ev784_max_err.max(err);
                            }
                        }
                        if m >= 3 {
                            chain_solve_m0_min_def =
                                chain_solve_m0_min_def.min(c.chain_bw_solve_deficit_xl);
                            chain_solve_dreg_m0_min_def =
                                chain_solve_dreg_m0_min_def.min(c.chain_bw_solve_deficit_dreg);
                            chain_max_c_req = chain_max_c_req.max(c.chain_c_req);
                        }
                        if m == 5 {
                            chain_write_m0_m5_max_def =
                                chain_write_m0_m5_max_def.max(c.chain_tree_write_deficit_stream);
                        }
                        if n == 131 && m == 5 {
                            ecc2k130_m5_chain_write_def = c.chain_tree_write_deficit_stream;
                            ecc2k130_m5_chain_solve_dreg = c.chain_bw_solve_deficit_dreg;
                            ecc2k130_m5_chain_c_req = c.chain_c_req;
                        }
                        if n == 409 && m >= 3 {
                            b409_m0_best_unchain_def =
                                b409_m0_best_unchain_def.min(c.unchain_write_deficit_stream);
                        }
                    }
                    if metric == CostMetric::M1MeshAt && use_frob && m >= 3 {
                        chain_solve_m1_min_def =
                            chain_solve_m1_min_def.min(c.chain_bw_solve_deficit_xl);
                        if n == 409 {
                            b409_m1_best_unchain_def =
                                b409_m1_best_unchain_def.min(c.unchain_write_deficit_stream);
                        }
                    }
                    if metric == CostMetric::M2TxM && use_frob && m >= 3 {
                        chain_solve_m2_min_def =
                            chain_solve_m2_min_def.min(c.chain_bw_solve_deficit_xl);
                        if n == 571 {
                            b571_m2_best_unchain_def =
                                b571_m2_best_unchain_def.min(c.unchain_write_deficit_stream);
                        }
                    }

                    writeln!(
                        p2a_w,
                        "{{\"n\":{},\"label\":\"{}\",\"m\":{},\"metric\":\"{}\",\
                        \"use_frobenius\":{},\"l_opt\":{},\"frob_r\":{:.6},\
                        \"log2_rho\":{:.6},\"log2_la\":{:.6},\"log2_mem_entries\":{:.6},\
                        \"log2_attempts\":{:.6},\"log2_budget\":{:.6},\
                        \"viable_free_oracle\":{},\"unchain_vars\":{},\"unchain_bool_deg\":{},\
                        \"unchain_log2_anf\":{:.6},\"unchain_write_deficit_stream\":{:.6},\
                        \"unchain_write_deficit_mat\":{:.6},\"unchain_lin_solve_deficit\":{:.6},\
                        \"unchain_c_req\":{:.6},\"chain_vars\":{},\"chain_eqs\":{},\
                        \"chain_lin_log2_distinct\":{:.6},\"chain_tree_log2_distinct\":{:.6},\
                        \"chain_tree_log2_written_terms\":{:.6},\
                        \"chain_naive_dense_deg3_eq_log2\":{:.6},\
                        \"chain_tree_write_deficit_stream\":{:.6},\
                        \"chain_tree_write_deficit_mat\":{:.6},\
                        \"chain_d_xl_min\":{},\"chain_d_reg\":{},\
                        \"chain_log2_mac_cols_xl\":{:.6},\"chain_log2_mac_cols_dreg\":{:.6},\
                        \"chain_bw_solve_deficit_xl\":{:.6},\
                        \"chain_bw_solve_deficit_dreg\":{:.6},\"chain_c_req\":{:.6}}}",
                        c.n,
                        c.label,
                        c.m,
                        c.metric,
                        c.use_frobenius,
                        c.l_opt,
                        c.frob_r,
                        c.log2_rho,
                        c.log2_la,
                        c.log2_mem_entries,
                        c.log2_attempts,
                        c.log2_budget,
                        c.viable_free_oracle,
                        c.unchain_vars,
                        c.unchain_bool_deg,
                        c.unchain_log2_anf,
                        c.unchain_write_deficit_stream,
                        c.unchain_write_deficit_mat,
                        c.unchain_lin_solve_deficit,
                        c.unchain_c_req,
                        c.chain_vars,
                        c.chain_eqs,
                        c.chain_lin_log2_distinct,
                        c.chain_tree_log2_distinct,
                        c.chain_tree_log2_written_terms,
                        c.chain_naive_dense_deg3_eq_log2,
                        c.chain_tree_write_deficit_stream,
                        c.chain_tree_write_deficit_mat,
                        c.chain_d_xl_min,
                        c.chain_d_reg,
                        c.chain_log2_mac_cols_xl,
                        c.chain_log2_mac_cols_dreg,
                        c.chain_bw_solve_deficit_xl,
                        c.chain_bw_solve_deficit_dreg,
                        c.chain_c_req
                    )
                    .expect("write p2a");
                }
            }
        }
    }
    p2a_w.flush().expect("flush p2a");

    // -------------------------------------------------------------------------
    // PANEL 2B: Prime Crossover Sweep n in [113, 2503]
    // -------------------------------------------------------------------------
    let sweep = sweep_prime_crossovers(2503);
    let p2b_path = cli.out_dir.join("panel2_crossover_sweep.jsonl");
    let mut p2b_w = BufWriter::new(File::create(&p2b_path).expect("create panel2_crossover_sweep"));

    let mut x_unchain_write_m0: Option<usize> = None;
    let mut x_unchain_write_m1: Option<usize> = None;
    let mut x_unchain_write_m2: Option<usize> = None;
    let mut x_unchain_lin_m0: Option<usize> = None;
    let mut x_unchain_lin_m1: Option<usize> = None;
    let mut x_unchain_lin_m2: Option<usize> = None;
    let mut x_chain_write_m0: Option<usize> = None;
    let mut x_chain_solve_m0: Option<usize> = None;
    let mut x_chain_solve_m1: Option<usize> = None;
    let mut x_chain_solve_m2: Option<usize> = None;

    for pt in &sweep {
        if x_unchain_write_m0.is_none() && pt.unchain_write_m0_deficit <= 0.0 {
            x_unchain_write_m0 = Some(pt.n);
        }
        if x_unchain_write_m1.is_none() && pt.unchain_write_m1_deficit <= 0.0 {
            x_unchain_write_m1 = Some(pt.n);
        }
        if x_unchain_write_m2.is_none() && pt.unchain_write_m2_deficit <= 0.0 {
            x_unchain_write_m2 = Some(pt.n);
        }
        if x_unchain_lin_m0.is_none() && pt.unchain_lin_m0_deficit <= 0.0 {
            x_unchain_lin_m0 = Some(pt.n);
        }
        if x_unchain_lin_m1.is_none() && pt.unchain_lin_m1_deficit <= 0.0 {
            x_unchain_lin_m1 = Some(pt.n);
        }
        if x_unchain_lin_m2.is_none() && pt.unchain_lin_m2_deficit <= 0.0 {
            x_unchain_lin_m2 = Some(pt.n);
        }
        if x_chain_write_m0.is_none() && pt.chain_write_m0_deficit <= 0.0 {
            x_chain_write_m0 = Some(pt.n);
        }
        if x_chain_solve_m0.is_none() && pt.chain_solve_xl_m0_deficit <= 0.0 {
            x_chain_solve_m0 = Some(pt.n);
        }
        if x_chain_solve_m1.is_none() && pt.chain_solve_xl_m1_deficit <= 0.0 {
            x_chain_solve_m1 = Some(pt.n);
        }
        if x_chain_solve_m2.is_none() && pt.chain_solve_xl_m2_deficit <= 0.0 {
            x_chain_solve_m2 = Some(pt.n);
        }

        writeln!(
            p2b_w,
            "{{\"n\":{},\"best_m_m0\":{},\"unchain_write_m0\":{:.4},\
            \"best_m_m1\":{},\"unchain_write_m1\":{:.4},\
            \"best_m_m2\":{},\"unchain_write_m2\":{:.4},\
            \"unchain_lin_m0\":{:.4},\"unchain_lin_m1\":{:.4},\"unchain_lin_m2\":{:.4},\
            \"chain_write_m0\":{:.4},\"chain_solve_xl_m0\":{:.4},\
            \"chain_solve_xl_m1\":{:.4},\"chain_solve_xl_m2\":{:.4},\
            \"min_viable_m_m0\":{},\"min_viable_m_m1\":{},\"min_viable_m_m2\":{}}}",
            pt.n,
            pt.best_m_unchain_write_m0,
            pt.unchain_write_m0_deficit,
            pt.best_m_unchain_write_m1,
            pt.unchain_write_m1_deficit,
            pt.best_m_unchain_write_m2,
            pt.unchain_write_m2_deficit,
            pt.unchain_lin_m0_deficit,
            pt.unchain_lin_m1_deficit,
            pt.unchain_lin_m2_deficit,
            pt.chain_write_m0_deficit,
            pt.chain_solve_xl_m0_deficit,
            pt.chain_solve_xl_m1_deficit,
            pt.chain_solve_xl_m2_deficit,
            pt.min_viable_m_m0,
            pt.min_viable_m_m1,
            pt.min_viable_m_m2
        )
        .expect("write p2b");
    }
    p2b_w.flush().expect("flush p2b");

    let wall_s = start.elapsed().as_secs_f64();
    let peak_rss_mib = (read_vm_hwm_kib() as f64) / 1024.0;
    let opt_json = |v: Option<usize>| match v {
        Some(x) => x.to_string(),
        None => "null".to_string(),
    };

    let summary_path = cli.out_dir.join("summary.json");
    let summary_json = format!(
        "{{\n  \"experiment_id\": \"EXP-ICPERF-WRITABILITY-001\",\n  \"lead_id\": \"LEAD-ICP-icperf-writability-boundary\",\n  \"transfers_to_prime_field_fp\": false,\n  \"chained_anf_builds\": {},\n  \"chained_anf_discrepancies\": {},\n  \"unchained_anf_cells\": {},\n  \"unchained_deg_discrepancies\": {},\n  \"unchained_anf_density_min\": {:.6},\n  \"unchained_anf_density_max\": {:.6},\n  \"n43_m6_lin_distinct_monomials\": {},\n  \"n43_m6_tree_distinct_monomials\": {},\n  \"frob_boolean_max_deg_drop\": {},\n  \"frob_boolean_max_mon_drop\": {},\n  \"frob_pos_control_ratio\": {:.6},\n  \"frob_pos_control_mismatches\": {},\n  \"ev784_max_abs_err_bits\": {:.9},\n  \"ecc2k130_m5_chain_write_deficit_bits\": {:.4},\n  \"ecc2k130_m5_chain_solve_dreg_deficit_bits\": {:.4},\n  \"ecc2k130_m5_chain_c_req\": {:.6},\n  \"chain_write_m0_m5_max_deficit_bits\": {:.4},\n  \"chained_solve_m0_min_deficit_bits\": {:.4},\n  \"chained_solve_dreg_m0_min_deficit_bits\": {:.4},\n  \"chained_solve_m1_min_deficit_bits\": {:.4},\n  \"chained_solve_m2_min_deficit_bits\": {:.4},\n  \"chained_max_c_req\": {:.6},\n  \"b409_m0_best_unchain_write_deficit_bits\": {:.4},\n  \"b409_m1_best_unchain_write_deficit_bits\": {:.4},\n  \"b571_m2_best_unchain_write_deficit_bits\": {:.4},\n  \"crossover_unchained_write_m0\": {},\n  \"crossover_unchained_write_m1\": {},\n  \"crossover_unchained_write_m2\": {},\n  \"crossover_unchained_lin_m0\": {},\n  \"crossover_unchained_lin_m1\": {},\n  \"crossover_unchained_lin_m2\": {},\n  \"crossover_chain_write_m0\": {},\n  \"chained_m0_crossover_finite\": {},\n  \"chained_m1_crossover_finite\": {},\n  \"chained_m2_crossover_finite\": {},\n  \"prime_sweep_count\": {},\n  \"peak_rss_mib\": {:.3},\n  \"wall_seconds\": {:.3}\n}}\n",
        chained_builds,
        chained_discrepancies,
        unchained_cells.len(),
        unchained_deg_discrepancies,
        unchained_density_min,
        unchained_density_max,
        max_n43_m6_lin_monomials,
        max_n43_m6_tree_monomials,
        frob_max_deg_drop,
        frob_max_mon_drop,
        frob_pos_ratio_min,
        frob_pos_mismatches,
        ev784_max_err,
        ecc2k130_m5_chain_write_def,
        ecc2k130_m5_chain_solve_dreg,
        ecc2k130_m5_chain_c_req,
        chain_write_m0_m5_max_def,
        chain_solve_m0_min_def,
        chain_solve_dreg_m0_min_def,
        chain_solve_m1_min_def,
        chain_solve_m2_min_def,
        chain_max_c_req,
        b409_m0_best_unchain_def,
        b409_m1_best_unchain_def,
        b571_m2_best_unchain_def,
        opt_json(x_unchain_write_m0),
        opt_json(x_unchain_write_m1),
        opt_json(x_unchain_write_m2),
        opt_json(x_unchain_lin_m0),
        opt_json(x_unchain_lin_m1),
        opt_json(x_unchain_lin_m2),
        opt_json(x_chain_write_m0),
        x_chain_solve_m0.is_some(),
        x_chain_solve_m1.is_some(),
        x_chain_solve_m2.is_some(),
        sweep.len(),
        peak_rss_mib,
        wall_s
    );
    fs::write(&summary_path, summary_json).expect("write summary.json");
    println!(
        "EXP-ICPERF-WRITABILITY-001 complete in {:.3}s (peak RSS {:.2} MiB, chained_discrepancies={}, ev784_max_err={:.3e})",
        wall_s, peak_rss_mib, chained_discrepancies, ev784_max_err
    );
}
