#![forbid(unsafe_code)]

use bin_semaev_merge_tree_dp::cost_model::run_panel3;
use bin_semaev_merge_tree_dp::dp_closure::{
    run_symbolic_dp_tree, run_value_table_dp, sample_random_subset, sample_symbolic_planted,
    BooleanEvalTable,
};
use bin_semaev_merge_tree_dp::gf2n::{BinaryCurve, Gf2n};
use bin_semaev_merge_tree_dp::trees::{
    run_msolve_f4, run_native_macaulay_gf2, ChainInstance, MergeTree, WeilSystem,
};
use bin_semaev_merge_tree_dp::{fmt_f64, json_escape, JsonVal, SplitMix64};
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;
use std::thread;
use std::time::Instant;

struct MsolveTask {
    task_idx: usize,
    cell_id: String,
    instance_idx: usize,
    planted: bool,
    n: usize,
    m: usize,
    l: usize,
    topology: String,
    sys: WeilSystem,
}

struct MsolveRecord {
    task_idx: usize,
    cell_id: String,
    instance_idx: usize,
    planted: bool,
    n: usize,
    m: usize,
    l: usize,
    topology: String,
    num_vars: usize,
    num_eqs: usize,
    num_blocks: usize,
    num_links: usize,
    sigma_top_total_cubic: usize,
    sigma_top_distinct_cubic: usize,
    d_f4: usize,
    peak_rows: usize,
    peak_cols: usize,
    peak_cells: u64,
    pairs_reduced: usize,
    zero_reductions: usize,
    basis_size: usize,
    wall_s: f64,
    exit_ok: bool,
    is_unsat: bool,
    witness_gb_verified: Option<bool>,
    unique_linear_recovered: bool,
}

type NativeMacRow = (String, usize, String, usize, usize, usize, usize, usize, Option<bool>);
type DpSummaryRow = (usize, usize, usize, String, usize, usize, usize, bool, bool);

fn parse_hex_u32(s: &str) -> u32 {
    let trimmed = s.strip_prefix("0x").or_else(|| s.strip_prefix("0X")).unwrap_or(s);
    u32::from_str_radix(trimmed, 16).expect("valid hex polynomial")
}

fn main() {
    let t_start = Instant::now();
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
            other => panic!("unknown arg {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let seeds_raw = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let seeds = JsonVal::parse(&seeds_raw).expect("parse SEEDS.json");
    let streams = seeds.get("streams").expect("streams");

    // Load curves
    let mut curves: BTreeMap<usize, BinaryCurve> = BTreeMap::new();
    for c in seeds.get("curves_gf2n").expect("curves_gf2n").as_arr() {
        let n = c.get("n").unwrap().as_usize();
        let poly = parse_hex_u32(c.get("poly_hex").unwrap().as_str());
        let a = c.get("a").unwrap().as_u64() as u16;
        let b = c.get("b").unwrap().as_u64() as u16;
        let f = Gf2n::new(n, poly);
        assert!(f.is_irreducible(), "irreducible check failed for n={n}");
        curves.insert(n, BinaryCurve::new(f, a, b));
    }

    // =========================================================================
    // PANEL 1A: Live msolve 0.11.0 F4 across ALL m=4 (2 trees) & m=5 (3 trees)
    // =========================================================================
    let mut rng_msolve = SplitMix64::new(streams.get("panel1_msolve_instances").unwrap().as_u64());
    let mut tasks: Vec<MsolveTask> = Vec::new();
    let mut native_mac_rows: Vec<NativeMacRow> = Vec::new();
    let mut task_idx = 0usize;

    for cell in seeds.get("panel1_msolve_cells").unwrap().as_arr() {
        let n = cell.get("n").unwrap().as_usize();
        let m = cell.get("m").unwrap().as_usize();
        let l = cell.get("l").unwrap().as_usize();
        let n_planted = cell.get("planted").unwrap().as_usize();
        let n_random = cell.get("random").unwrap().as_usize();
        let curve = curves[&n];
        let trees = MergeTree::catalog_for_m(m);
        let cell_id = format!("n{n}_m{m}_l{l}");

        for inst_i in 0..(n_planted + n_random) {
            let planted = inst_i < n_planted;
            let inst = if planted {
                ChainInstance::sample_planted(curve, m, l, &mut rng_msolve)
            } else {
                ChainInstance::sample_random(curve, m, l, &mut rng_msolve)
            };
            for (tname, tree) in &trees {
                let sys = WeilSystem::build(&inst, tree);
                // Native bit-packed GF(2) Macaulay cross-check on n=5, m=4, l=2 (N=18)
                if n == 5 && m == 4 && l == 2 {
                    for deg in [3usize, 4] {
                        let mr = run_native_macaulay_gf2(&sys, deg);
                        native_mac_rows.push((
                            cell_id.clone(),
                            inst_i,
                            (*tname).to_string(),
                            deg,
                            mr.num_cols,
                            mr.rank,
                            mr.degree_falls,
                            mr.linear_eqs_found,
                            mr.witness_satisfied,
                        ));
                    }
                }
                tasks.push(MsolveTask {
                    task_idx,
                    cell_id: cell_id.clone(),
                    instance_idx: inst_i,
                    planted,
                    n,
                    m,
                    l,
                    topology: (*tname).to_string(),
                    sys,
                });
                task_idx += 1;
            }
        }
    }

    // Run live msolve 0.11.0 tasks in parallel across available threads (deterministic sort by task_idx)
    let workers = thread::available_parallelism()
        .map(|p| p.get().min(16))
        .unwrap_or(4);
    let mut msolve_records: Vec<MsolveRecord> = Vec::with_capacity(tasks.len());
    let chunk_size = tasks.len().div_ceil(workers).max(1);
    thread::scope(|scope| {
        let mut handles = Vec::new();
        for chunk in tasks.chunks(chunk_size) {
            handles.push(scope.spawn(move || {
                let mut local = Vec::with_capacity(chunk.len());
                for t in chunk {
                    let res = run_msolve_f4(&t.sys);
                    local.push(MsolveRecord {
                        task_idx: t.task_idx,
                        cell_id: t.cell_id.clone(),
                        instance_idx: t.instance_idx,
                        planted: t.planted,
                        n: t.n,
                        m: t.m,
                        l: t.l,
                        topology: t.topology.clone(),
                        num_vars: t.sys.num_vars,
                        num_eqs: t.sys.equations.len(),
                        num_blocks: t.sys.num_blocks,
                        num_links: t.sys.num_links,
                        sigma_top_total_cubic: t.sys.sigma_top_total_cubic,
                        sigma_top_distinct_cubic: t.sys.sigma_top_distinct_cubic,
                        d_f4: res.d_f4,
                        peak_rows: res.peak_rows,
                        peak_cols: res.peak_cols,
                        peak_cells: res.peak_cells,
                        pairs_reduced: res.pairs_reduced,
                        zero_reductions: res.zero_reductions,
                        basis_size: res.basis_size,
                        wall_s: res.wall_s,
                        exit_ok: res.exit_ok,
                        is_unsat: res.is_unsat,
                        witness_gb_verified: res.witness_gb_verified,
                        unique_linear_recovered: res.unique_linear_recovered,
                    });
                }
                local
            }));
        }
        for h in handles {
            msolve_records.extend(h.join().expect("msolve worker thread"));
        }
    });
    msolve_records.sort_by_key(|r| r.task_idx);

    // Aggregate Panel 1A topology comparisons on matched (cell_id, instance_idx)
    let mut by_inst: BTreeMap<(String, usize), Vec<&MsolveRecord>> = BTreeMap::new();
    for r in &msolve_records {
        by_inst
            .entry((r.cell_id.clone(), r.instance_idx))
            .or_default()
            .push(r);
    }
    let total_msolve_solves = msolve_records.len();
    let msolve_all_exit_ok = msolve_records.iter().all(|r| r.exit_ok);
    let planted_msolve_total = msolve_records.iter().filter(|r| r.planted).count();
    let planted_msolve_verified = msolve_records
        .iter()
        .filter(|r| r.planted && r.witness_gb_verified == Some(true))
        .count();
    let var_count_all_invariant = msolve_records
        .iter()
        .all(|r| r.num_vars == (r.m - 2) * r.n + r.m * r.l && r.num_eqs == (r.m - 1) * r.n);

    let mut non_cat_lower_df4 = 0usize;
    let mut non_cat_equal_df4 = 0usize;
    let mut non_cat_higher_df4 = 0usize;
    let mut non_cat_comparisons = 0usize;
    for recs in by_inst.values() {
        if let Some(cat) = recs.iter().find(|r| r.topology.contains("caterpillar")) {
            for other in recs {
                if other.topology == cat.topology {
                    continue;
                }
                non_cat_comparisons += 1;
                if other.d_f4 < cat.d_f4 {
                    non_cat_lower_df4 += 1;
                } else if other.d_f4 == cat.d_f4 {
                    non_cat_equal_df4 += 1;
                } else {
                    non_cat_higher_df4 += 1;
                }
            }
        }
    }

    // =========================================================================
    // PANEL 1B + PANEL 2B: Value-Table DP & Exact GF(2) Cut-Closure Gate
    // =========================================================================
    let cl_params = seeds.get("panel1_closure_params").unwrap();
    let cl_ns: Vec<usize> = cl_params
        .get("n_values")
        .unwrap()
        .as_arr()
        .iter()
        .map(JsonVal::as_usize)
        .collect();
    let cl_ls: Vec<usize> = cl_params
        .get("l_values")
        .unwrap()
        .as_arr()
        .iter()
        .map(JsonVal::as_usize)
        .collect();
    let cl_ms: Vec<usize> = cl_params
        .get("m_values")
        .unwrap()
        .as_arr()
        .iter()
        .map(JsonVal::as_usize)
        .collect();
    let cl_insts = cl_params.get("instances_per_cell").unwrap().as_usize();
    let max_cl_deg = cl_params.get("max_closure_degree").unwrap().as_usize();
    let null_reps = cl_params.get("null_replicates").unwrap().as_usize();

    let mut eval_tables: BTreeMap<usize, BooleanEvalTable> = BTreeMap::new();
    for &n in &cl_ns {
        eval_tables.insert(n, BooleanEvalTable::build(n, max_cl_deg));
    }

    let mut rng_cl = SplitMix64::new(streams.get("panel1_closure_instances").unwrap().as_u64());
    let mut rng_null = SplitMix64::new(streams.get("panel1_closure_null").unwrap().as_u64());
    // Cache null closure curves by (n, size) for speed & exact size-matching
    let mut null_cache: BTreeMap<(usize, usize), (f64, Vec<f64>)> = BTreeMap::new();

    struct ClosureRow {
        n: usize,
        m: usize,
        l: usize,
        topology: String,
        inst_idx: usize,
        link_idx: usize,
        subtree_leaves: usize,
        set_size: usize,
        d_count: usize,
        d_zero: usize,
        d_zero_null_mean: f64,
        phi_at_dcount: f64,
        phi_null_at_dcount: f64,
        phi_ratio: f64,
        phi_d1: f64,
        phi_d2: f64,
        phi_d3: f64,
        phi_d4: f64,
    }

    let mut pos_ctrl_total = 0usize;
    let mut pos_ctrl_pass = 0usize;
    let mut dp_runs_total = 0usize;
    let mut dp_runs_recovered = 0usize;
    let mut closure_rows: Vec<ClosureRow> = Vec::new();
    let mut dp_summary_rows: Vec<DpSummaryRow> = Vec::new();

    for &n in &cl_ns {
        let curve = curves[&n];
        let tbl = &eval_tables[&n];
        let q_sz = 1usize << n;
        for &l in &cl_ls {
            for &m in &cl_ms {
                let trees = MergeTree::catalog_for_m(m);
                for inst_idx in 0..cl_insts {
                    let inst = ChainInstance::sample_planted(curve, m, l, &mut rng_cl);
                    // Positive control on leaf affine subspace P_1 = V_1
                    let leaf0 = inst.subspaces[0].elements();
                    let (dz_leaf, phi_leaf) = tbl.d_zero_and_curve(&leaf0);
                    pos_ctrl_total += 1;
                    if dz_leaf == 1 && phi_leaf[0] == 0.0 {
                        pos_ctrl_pass += 1;
                    }

                    for (tname, tree) in &trees {
                        let dp = run_value_table_dp(&inst, tname, tree);
                        dp_runs_total += 1;
                        if dp.target_reached && dp.recovered_witness_valid {
                            dp_runs_recovered += 1;
                        }
                        dp_summary_rows.push((
                            n,
                            m,
                            l,
                            (*tname).to_string(),
                            dp.full_state_vector_width,
                            dp.max_internal_link_size,
                            dp.root_reachable_size,
                            dp.target_reached,
                            dp.recovered_witness_valid,
                        ));

                        for (link_idx, (sub_leaves, p_set)) in
                            dp.internal_link_sets.iter().enumerate()
                        {
                            let sz = p_set.len();
                            if sz <= 1 || sz >= q_sz {
                                continue;
                            }
                            let (dz, phi_c) = tbl.d_zero_and_curve(p_set);
                            let d_cnt = BooleanEvalTable::d_count(n, sz);
                            let (dz_null, phi_null_c) = null_cache
                                .entry((n, sz))
                                .or_insert_with(|| {
                                    let mut dz_sum = 0.0;
                                    let mut phi_sums = vec![0.0; max_cl_deg];
                                    for _ in 0..null_reps {
                                        let rsub = sample_random_subset(n, sz, &mut rng_null);
                                        let (rdz, rphi) = tbl.d_zero_and_curve(&rsub);
                                        dz_sum += rdz as f64;
                                        for (a, &v) in phi_sums.iter_mut().zip(rphi.iter()) {
                                            *a += v;
                                        }
                                    }
                                    let denom = null_reps as f64;
                                    (
                                        dz_sum / denom,
                                        phi_sums.into_iter().map(|v| v / denom).collect(),
                                    )
                                })
                                .clone();

                            // Evaluate phi ratio at the highest non-trivial degree where null > 0
                            // (typically d_count - 1 or d_count, clamped to 1..=max_cl_deg)
                            let d_probe = d_cnt.clamp(1, max_cl_deg);
                            let d_idx = if phi_null_c[d_probe - 1] > 1e-12 {
                                d_probe - 1
                            } else if d_probe >= 2 && phi_null_c[d_probe - 2] > 1e-12 {
                                d_probe - 2
                            } else {
                                0
                            };
                            let phi_at = phi_c[d_idx];
                            let phi_null_at = phi_null_c[d_idx];
                            let phi_ratio = if phi_null_at > 1e-12 {
                                phi_at / phi_null_at
                            } else if phi_at == 0.0 {
                                1.0
                            } else {
                                f64::INFINITY
                            };

                            closure_rows.push(ClosureRow {
                                n,
                                m,
                                l,
                                topology: (*tname).to_string(),
                                inst_idx,
                                link_idx,
                                subtree_leaves: *sub_leaves,
                                set_size: sz,
                                d_count: d_cnt,
                                d_zero: dz,
                                d_zero_null_mean: dz_null,
                                phi_at_dcount: phi_at,
                                phi_null_at_dcount: phi_null_at,
                                phi_ratio,
                                phi_d1: phi_c[0],
                                phi_d2: phi_c[1],
                                phi_d3: phi_c[2],
                                phi_d4: phi_c[3],
                            });
                        }
                    }
                }
            }
        }
    }

    // =========================================================================
    // PANEL 2A: Symbolic Algebraic Elimination DP across m = 2..6 (13 trees)
    // =========================================================================
    let p2_params = seeds.get("panel2_params").unwrap();
    let sym_ns: Vec<usize> = p2_params
        .get("symbolic_n_values")
        .unwrap()
        .as_arr()
        .iter()
        .map(JsonVal::as_usize)
        .collect();
    let sym_ms: Vec<usize> = p2_params
        .get("symbolic_m_values")
        .unwrap()
        .as_arr()
        .iter()
        .map(JsonVal::as_usize)
        .collect();
    let sym_insts = p2_params
        .get("symbolic_instances_per_cell")
        .unwrap()
        .as_usize();

    let mut rng_sym = SplitMix64::new(streams.get("panel2_symbolic_dp").unwrap().as_u64());
    struct SymRow {
        n: usize,
        m: usize,
        inst_idx: usize,
        topology: String,
        expected_deg: usize,
        observed_deg: usize,
        planted_root_zero: bool,
        monic_matches_caterpillar: bool,
    }
    let mut sym_rows: Vec<SymRow> = Vec::new();
    for &n in &sym_ns {
        let curve = curves[&n];
        for &m in &sym_ms {
            let trees = MergeTree::catalog_for_m(m);
            for inst_idx in 0..sym_insts {
                let (xs, target_x) = sample_symbolic_planted(&curve, m, &mut rng_sym);
                let mut ref_monic: Option<Vec<u16>> = None;
                for (tname, tree) in &trees {
                    let sr = run_symbolic_dp_tree(&curve, tname, tree, &xs, target_x);
                    let matches = match &ref_monic {
                        None => {
                            ref_monic = Some(sr.monic_coeffs.clone());
                            true
                        }
                        Some(rm) => rm == &sr.monic_coeffs,
                    };
                    sym_rows.push(SymRow {
                        n,
                        m,
                        inst_idx,
                        topology: sr.topology,
                        expected_deg: sr.expected_deg,
                        observed_deg: sr.observed_deg,
                        planted_root_zero: sr.planted_root_zero,
                        monic_matches_caterpillar: matches,
                    });
                }
            }
        }
    }

    let sym_total = sym_rows.len();
    let sym_deg_exact = sym_rows
        .iter()
        .filter(|r| r.observed_deg == r.expected_deg)
        .count();
    let sym_poly_parity = sym_rows
        .iter()
        .filter(|r| r.monic_matches_caterpillar)
        .count();
    let sym_root_zero = sym_rows.iter().filter(|r| r.planted_root_zero).count();

    // =========================================================================
    // PANEL 3: Chain Length t <= m & Memory-Charged vOW (6nW) Crossover
    // =========================================================================
    let p3p = seeds.get("panel3_params").unwrap();
    let nist_primes: Vec<usize> = p3p
        .get("nist_certicom_primes")
        .unwrap()
        .as_arr()
        .iter()
        .map(JsonVal::as_usize)
        .collect();
    let ptm_ns: Vec<usize> = p3p
        .get("proves_too_much_n")
        .unwrap()
        .as_arr()
        .iter()
        .map(JsonVal::as_usize)
        .collect();
    let p3 = run_panel3(
        p3p.get("n_min").unwrap().as_usize(),
        p3p.get("n_max").unwrap().as_usize(),
        p3p.get("n_step_report").unwrap().as_usize(),
        &nist_primes,
        p3p.get("m_min").unwrap().as_usize(),
        p3p.get("m_max").unwrap().as_usize(),
        p3p.get("m_max_ext").unwrap().as_usize(),
        p3p.get("vow_grid_max_log2").unwrap().as_usize(),
        p3p.get("proves_too_much_reward_bits").unwrap().as_f64(),
        &ptm_ns,
    );

    // Closure aggregate statistics (non-trivial links where null leak > 0)
    let nontrivial_ratios: Vec<f64> = closure_rows
        .iter()
        .filter(|r| r.phi_null_at_dcount > 0.01 && r.phi_ratio.is_finite())
        .map(|r| r.phi_ratio)
        .collect();
    let mean_phi_ratio = if nontrivial_ratios.is_empty() {
        1.0
    } else {
        nontrivial_ratios.iter().sum::<f64>() / (nontrivial_ratios.len() as f64)
    };
    let d_zero_within_1_of_null = closure_rows
        .iter()
        .filter(|r| ((r.d_zero as f64) - r.d_zero_null_mean).abs() <= 1.05)
        .count();

    let total_wall_s = t_start.elapsed().as_secs_f64();

    // =========================================================================
    // Emit deterministic JSON results
    // =========================================================================
    let mut out = String::with_capacity(256 * 1024);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"BIN-SEMAEV-MERGE-TREE-DP-20261225\",\n");
    out.push_str("  \"transfers_to_prime_field_fp\": false,\n");
    out.push_str(&format!("  \"wall_s\": {:.4},\n", total_wall_s));

    // Panel 1 summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_msolve_solves\": {},\n", total_msolve_solves));
    out.push_str(&format!("    \"msolve_all_exit_ok\": {},\n", msolve_all_exit_ok));
    out.push_str(&format!("    \"var_count_all_invariant\": {},\n", var_count_all_invariant));
    out.push_str(&format!("    \"planted_msolve_total\": {},\n", planted_msolve_total));
    out.push_str(&format!("    \"planted_msolve_verified\": {},\n", planted_msolve_verified));
    out.push_str(&format!("    \"non_cat_comparisons\": {},\n", non_cat_comparisons));
    out.push_str(&format!("    \"non_cat_lower_df4\": {},\n", non_cat_lower_df4));
    out.push_str(&format!("    \"non_cat_equal_df4\": {},\n", non_cat_equal_df4));
    out.push_str(&format!("    \"non_cat_higher_df4\": {},\n", non_cat_higher_df4));
    out.push_str(&format!("    \"native_macaulay_checks\": {},\n", native_mac_rows.len()));
    out.push_str(&format!(
        "    \"native_macaulay_all_witness_ok\": {},\n",
        native_mac_rows.iter().all(|r| r.8 != Some(false))
    ));
    out.push_str(&format!("    \"closure_pos_ctrl_total\": {},\n", pos_ctrl_total));
    out.push_str(&format!("    \"closure_pos_ctrl_pass\": {},\n", pos_ctrl_pass));
    out.push_str(&format!("    \"closure_internal_link_rows\": {},\n", closure_rows.len()));
    out.push_str(&format!("    \"closure_mean_phi_ratio\": {},\n", fmt_f64(mean_phi_ratio)));
    out.push_str(&format!("    \"closure_dzero_within_1_of_null\": {}\n", d_zero_within_1_of_null));
    out.push_str("  },\n");

    // Panel 2 summary
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"symbolic_dp_total_runs\": {},\n", sym_total));
    out.push_str(&format!("    \"symbolic_dp_deg_exact\": {},\n", sym_deg_exact));
    out.push_str(&format!("    \"symbolic_dp_monic_parity\": {},\n", sym_poly_parity));
    out.push_str(&format!("    \"symbolic_dp_planted_root_zero\": {},\n", sym_root_zero));
    out.push_str(&format!("    \"value_dp_total_runs\": {},\n", dp_runs_total));
    out.push_str(&format!("    \"value_dp_recovered\": {}\n", dp_runs_recovered));
    out.push_str("  },\n");

    // Panel 3 summary
    out.push_str("  \"panel3_summary\": {\n");
    out.push_str(&format!(
        "    \"t_star_eq_m_star_count_250_600\": {},\n",
        p3.t_star_eq_m_star_count_250_600
    ));
    out.push_str(&format!(
        "    \"t_star_eq_m_star_total_250_600\": {},\n",
        p3.t_star_eq_m_star_total_250_600
    ));
    out.push_str(&format!(
        "    \"t_star_eq_m_star_nist_count\": {},\n",
        p3.t_star_eq_m_star_nist_count
    ));
    out.push_str(&format!(
        "    \"t_star_eq_m_star_nist_total\": {},\n",
        p3.t_star_eq_m_star_nist_total
    ));
    out.push_str(&format!(
        "    \"saturated_cells_250_600\": {},\n",
        p3.saturated_cells_250_600
    ));
    out.push_str(&format!(
        "    \"max_log2_a_250_600\": {},\n",
        fmt_f64(p3.max_log2_a_250_600)
    ));
    out.push_str(&format!(
        "    \"proves_too_much_matches\": {},\n",
        p3.proves_too_much_matches
    ));
    out.push_str(&format!(
        "    \"proves_too_much_total\": {},\n",
        p3.proves_too_much_total
    ));
    out.push_str(&format!("    \"zero_yield_all_t2\": {},\n", p3.zero_yield_all_t2));
    out.push_str(&format!(
        "    \"vow_grid_min_excess_bits\": {},\n",
        fmt_f64(p3.vow_grid_min_excess_bits)
    ));
    out.push_str(&format!(
        "    \"vow_ray_max_abs_err_bits\": {},\n",
        fmt_f64(p3.vow_ray_max_abs_err_bits)
    ));
    out.push_str(&format!(
        "    \"vow_record_excess_bits_409\": {},\n",
        fmt_f64(p3.vow_record_excess_bits_409)
    ));
    out.push_str(&format!(
        "    \"hard_budget_409_sparse_bits\": {},\n",
        fmt_f64(p3.hard_budget_409_sparse_bits)
    ));
    out.push_str(&format!(
        "    \"hard_budget_409_sparse_m\": {},\n",
        p3.hard_budget_409_sparse_m
    ));
    out.push_str(&format!(
        "    \"hard_budget_409_dense_bits\": {},\n",
        fmt_f64(p3.hard_budget_409_dense_bits)
    ));
    out.push_str(&format!(
        "    \"hard_budget_409_dense_m\": {},\n",
        p3.hard_budget_409_dense_m
    ));
    out.push_str(&format!(
        "    \"alpha_flip_409_record_dense\": {},\n",
        fmt_f64(p3.alpha_flip_409_record_dense)
    ));
    out.push_str(&format!(
        "    \"alpha_flip_409_record_sparse\": {},\n",
        fmt_f64(p3.alpha_flip_409_record_sparse)
    ));
    out.push_str(&format!(
        "    \"alpha_flip_409_coherent_dense\": {},\n",
        fmt_f64(p3.alpha_flip_409_coherent_dense)
    ));
    out.push_str(&format!(
        "    \"alpha_flip_409_coherent_sparse\": {},\n",
        fmt_f64(p3.alpha_flip_409_coherent_sparse)
    ));
    out.push_str("    \"transfers_to_prime_field_fp\": false\n");
    out.push_str("  },\n");

    // Detailed msolve rows
    out.push_str("  \"panel1_msolve_rows\": [\n");
    for (idx, r) in msolve_records.iter().enumerate() {
        let comma = if idx + 1 < msolve_records.len() { "," } else { "" };
        let wv = match r.witness_gb_verified {
            Some(true) => "true",
            Some(false) => "false",
            None => "null",
        };
        out.push_str(&format!(
            "    {{\"cell_id\":{},\"inst\":{},\"planted\":{},\"n\":{},\"m\":{},\"l\":{},\"topology\":{},\"N\":{},\"eqs\":{},\"blocks\":{},\"links\":{},\"sigma_cubic_total\":{},\"sigma_cubic_distinct\":{},\"d_f4\":{},\"peak_rows\":{},\"peak_cols\":{},\"peak_cells\":{},\"pairs_reduced\":{},\"zero_reductions\":{},\"basis_size\":{},\"wall_s\":{:.4},\"exit_ok\":{},\"is_unsat\":{},\"witness_gb_verified\":{},\"unique_linear\":{}}}{comma}\n",
            json_escape(&r.cell_id),
            r.instance_idx,
            r.planted,
            r.n,
            r.m,
            r.l,
            json_escape(&r.topology),
            r.num_vars,
            r.num_eqs,
            r.num_blocks,
            r.num_links,
            r.sigma_top_total_cubic,
            r.sigma_top_distinct_cubic,
            r.d_f4,
            r.peak_rows,
            r.peak_cols,
            r.peak_cells,
            r.pairs_reduced,
            r.zero_reductions,
            r.basis_size,
            r.wall_s,
            r.exit_ok,
            r.is_unsat,
            wv,
            r.unique_linear_recovered
        ));
    }
    out.push_str("  ],\n");

    // Native Macaulay cross-check rows
    out.push_str("  \"panel1_native_macaulay_rows\": [\n");
    for (idx, r) in native_mac_rows.iter().enumerate() {
        let comma = if idx + 1 < native_mac_rows.len() { "," } else { "" };
        let ws = match r.8 {
            Some(true) => "true",
            Some(false) => "false",
            None => "null",
        };
        out.push_str(&format!(
            "    {{\"cell_id\":{},\"inst\":{},\"topology\":{},\"degree\":{},\"cols\":{},\"rank\":{},\"degree_falls\":{},\"linear_eqs\":{},\"witness_ok\":{}}}{comma}\n",
            json_escape(&r.0),
            r.1,
            json_escape(&r.2),
            r.3,
            r.4,
            r.5,
            r.6,
            r.7,
            ws
        ));
    }
    out.push_str("  ],\n");

    // Closure rows
    out.push_str("  \"panel1_closure_rows\": [\n");
    for (idx, r) in closure_rows.iter().enumerate() {
        let comma = if idx + 1 < closure_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"n\":{},\"m\":{},\"l\":{},\"topology\":{},\"inst\":{},\"link\":{},\"subtree_leaves\":{},\"size\":{},\"d_count\":{},\"d_zero\":{},\"d_zero_null\":{},\"phi_at\":{},\"phi_null\":{},\"phi_ratio\":{},\"phi_d1\":{},\"phi_d2\":{},\"phi_d3\":{},\"phi_d4\":{}}}{comma}\n",
            r.n,
            r.m,
            r.l,
            json_escape(&r.topology),
            r.inst_idx,
            r.link_idx,
            r.subtree_leaves,
            r.set_size,
            r.d_count,
            r.d_zero,
            fmt_f64(r.d_zero_null_mean),
            fmt_f64(r.phi_at_dcount),
            fmt_f64(r.phi_null_at_dcount),
            fmt_f64(r.phi_ratio),
            fmt_f64(r.phi_d1),
            fmt_f64(r.phi_d2),
            fmt_f64(r.phi_d3),
            fmt_f64(r.phi_d4)
        ));
    }
    out.push_str("  ],\n");

    // Panel 2A Symbolic DP rows
    out.push_str("  \"panel2_symbolic_rows\": [\n");
    for (idx, r) in sym_rows.iter().enumerate() {
        let comma = if idx + 1 < sym_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"n\":{},\"m\":{},\"inst\":{},\"topology\":{},\"expected_deg\":{},\"observed_deg\":{},\"planted_root_zero\":{},\"monic_matches_caterpillar\":{}}}{comma}\n",
            r.n,
            r.m,
            r.inst_idx,
            json_escape(&r.topology),
            r.expected_deg,
            r.observed_deg,
            r.planted_root_zero,
            r.monic_matches_caterpillar
        ));
    }
    out.push_str("  ],\n");

    // Panel 2B Value-table DP rows
    out.push_str("  \"panel2_value_dp_rows\": [\n");
    for (idx, r) in dp_summary_rows.iter().enumerate() {
        let comma = if idx + 1 < dp_summary_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"n\":{},\"m\":{},\"l\":{},\"topology\":{},\"full_state_width\":{},\"max_link_size\":{},\"root_size\":{},\"target_reached\":{},\"witness_valid\":{}}}{comma}\n",
            r.0,
            r.1,
            r.2,
            json_escape(&r.3),
            r.4,
            r.5,
            r.6,
            r.7,
            r.8
        ));
    }
    out.push_str("  ],\n");

    // Panel 3 crossovers
    out.push_str("  \"panel3_crossovers\": [\n");
    for (idx, c) in p3.crossovers.iter().enumerate() {
        let comma = if idx + 1 < p3.crossovers.len() { "," } else { "" };
        let c100 = c
            .crossover_floor_100
            .map(|v| v.to_string())
            .unwrap_or_else(|| "null".to_string());
        let c250 = c
            .crossover_floor_250
            .map(|v| v.to_string())
            .unwrap_or_else(|| "null".to_string());
        out.push_str(&format!(
            "    {{\"solve_reading\":{},\"degree\":{},\"storage\":{},\"metric\":{},\"vow_mode\":{},\"crossover_floor_100\":{},\"crossover_floor_250\":{},\"at_search_floor\":{},\"margin_409\":{},\"margin_571\":{}}}{comma}\n",
            json_escape(&c.solve_reading),
            c.degree,
            json_escape(&c.storage),
            json_escape(&c.metric),
            json_escape(&c.vow_mode),
            c100,
            c250,
            c.at_search_floor,
            fmt_f64(c.margin_409),
            fmt_f64(c.margin_571)
        ));
    }
    out.push_str("  ],\n");

    // Panel 3 NIST/Certicom table
    out.push_str("  \"panel3_nist_table\": [\n");
    for (idx, r) in p3.nist_table.iter().enumerate() {
        let comma = if idx + 1 < p3.nist_table.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"n\":{},\"m_star\":{},\"semaev_time_l2\":{},\"semaev_mem_dense_l2\":{},\"semaev_mem_sparse_l2\":{},\"margin_m0_coh\":{},\"margin_m2_sparse_coh\":{},\"cut_entropy_d\":{}}}{comma}\n",
            r.0,
            r.1,
            fmt_f64(r.2),
            fmt_f64(r.3),
            fmt_f64(r.4),
            fmt_f64(r.5),
            fmt_f64(r.6),
            r.7
        ));
    }
    out.push_str("  ],\n");

    // Panel 3 step-10 table
    out.push_str("  \"panel3_step10_table\": [\n");
    for (idx, r) in p3.step10_table.iter().enumerate() {
        let comma = if idx + 1 < p3.step10_table.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"n\":{},\"m_star_mac4\":{},\"t_star_mac4\":{},\"margin_m0_coh\":{},\"margin_m2_sparse_coh\":{},\"margin_m2_dense_coh\":{},\"margin_m2_mac4_sparse_coh\":{}}}{comma}\n",
            r.0,
            r.1,
            r.2,
            fmt_f64(r.3),
            fmt_f64(r.4),
            fmt_f64(r.5),
            fmt_f64(r.6)
        ));
    }
    out.push_str("  ],\n");

    // Panel 3 reference & proves-too-much rows
    out.push_str("  \"panel3_yield_loss_refs\": [\n");
    for (idx, &(n, ms, yl)) in p3.yield_loss_bits_ref.iter().enumerate() {
        let comma = if idx + 1 < p3.yield_loss_bits_ref.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"n\":{},\"m_star\":{},\"yield_loss_bits\":{}}}{comma}\n",
            n,
            ms,
            fmt_f64(yl)
        ));
    }
    out.push_str("  ],\n");

    out.push_str("  \"panel3_proves_too_much\": [\n");
    for (idx, &(n, ms, ts, fl)) in p3.proves_too_much_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.proves_too_much_rows.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"n\":{},\"m_star\":{},\"t_star\":{},\"flipped\":{}}}{comma}\n",
            n, ms, ts, fl
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, out).expect("write results.json");
    eprintln!(
        "BIN-SEMAEV-MERGE-TREE-DP-20261225 complete in {:.2}s -> {}",
        total_wall_s, out_path
    );
}
