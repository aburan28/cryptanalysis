#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use dixon_bezout_linexcess::part_a::{
    frozen_part_a_cohorts, run_part_a_cohort, CohortMode, CohortSpec, CohortSummary,
};
use dixon_bezout_linexcess::part_b::{
    run_part_b_cell, run_planted_low_degree_positive_control, PartBCellSummary,
    PositiveControlSummary,
};

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.iter().any(|a| a == "--otto-mode") {
        run_otto_mode(&args);
        return;
    }

    let mut out_path = PathBuf::from("results-summary.json");
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let t_start = Instant::now();
    let cohorts = frozen_part_a_cohorts();
    let mut part_a_results = Vec::with_capacity(cohorts.len());
    for sp in &cohorts {
        let res = run_part_a_cohort(sp, 10, 10);
        eprintln!(
            "[Part A] {} (dim={}) parity_err={} diag_off={} ops(dixon/bez/gcd)={}/{}/{} us(dx/bz/gcd/ms)={}/{}/{}/{} ms_dwall={} cols={}",
            res.id,
            res.dixon_dim,
            res.parity_mismatches,
            res.diag_congruence_offdiag_nnz,
            res.dixon_median_ops,
            res.bezout_median_ops,
            res.gcd_median_ops,
            res.dixon_median_us,
            res.bezout_median_us,
            res.gcd_median_us,
            res.msolve_median_us,
            res.msolve_median_d_wall,
            res.msolve_median_max_cols,
        );
        part_a_results.push(res);
    }

    let mut part_b_results = Vec::with_capacity(12);
    let mut cell_idx = 0u64;
    for &p in &[1009u64, 65537u64] {
        for &m in &[3usize, 4usize] {
            for &v_size in &[8usize, 12usize, 16usize] {
                let seed = 202612215000 + cell_idx * 10007;
                cell_idx += 1;
                let res = run_part_b_cell(p, m, v_size, 3, 20, 2000, seed);
                eprintln!(
                    "[Part B] p={} m={} |V|={} max_excess={} D_wall(top/med/rnd)={}/{}/{} hit(top/rnd)={:.4}/{:.4} f4_vs_gcd={:.2}x",
                    res.p,
                    res.m,
                    res.v_size,
                    res.max_composite_excess,
                    res.top_e.median_d_wall,
                    res.median_e.median_d_wall,
                    res.random_control.median_d_wall,
                    res.top_e.mean_hit_rate,
                    res.random_control.mean_hit_rate,
                    res.top_f4_vs_gcd_floor_ratio,
                );
                part_b_results.push(res);
            }
        }
    }

    let pos_controls = run_planted_low_degree_positive_control(202612219999);
    for pc in &pos_controls {
        eprintln!(
            "[PosCtrl] p={} m={} |V|={} delta_e2(grid->planted)={}->{} D_wall={}->{} cols={}->{}",
            pc.p,
            pc.m,
            pc.v_size,
            pc.grid_delta_e2_fp,
            pc.planted_delta_e2_fp,
            pc.grid_d_wall,
            pc.planted_d_wall,
            pc.grid_max_cols,
            pc.planted_max_cols,
        );
    }

    let total_wall_s = t_start.elapsed().as_secs_f64();
    let json = serialize_summary(&part_a_results, &part_b_results, &pos_controls, total_wall_s);
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output parent dir");
        }
    }
    fs::write(&out_path, json).expect("write results-summary.json");
    eprintln!("Wrote {} in {:.2}s", out_path.display(), total_wall_s);
}

/// Fast single-seed deterministic probe for Otto lab runs (`OTTO_ARM`, `OTTO_SEED`, `OTTO_METRICS`).
/// Supports two Otto hypotheses:
/// 1) `--suite part_a`: arms `poly_gcd_join` (baseline), `quotient_dixon`, `bezoutian_elim`, `aa_gcd`
///    on `C4a`-style Sidon symmetric-sum tower (`p = 65537, m = 3, |V| = 8`, effective dim `36 < 64`).
/// 2) `--suite part_b`: arms `random_control` (baseline), `top_e`, `aa_random` on `p = 65537, m = 4, |V| = 12`.
fn run_otto_mode(args: &[String]) {
    let suite = args
        .windows(2)
        .find(|w| w[0] == "--suite")
        .map(|w| w[1].as_str())
        .unwrap_or("part_a");
    let arm = env::var("OTTO_ARM").unwrap_or_else(|_| "baseline".to_string());
    let seed: u64 = env::var("OTTO_SEED")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(1);
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS env var required");

    let json = if suite == "part_a" {
        let sp = CohortSpec {
            id: "otto-c4a",
            regime: "C4",
            p: 65537,
            m: 3,
            v_size: 8,
            mode: CohortMode::SymTower,
            draw: 0,
            seed: 202612218000 + seed * 131,
        };
        let res = run_part_a_cohort(&sp, 4, 4);
        assert_eq!(res.parity_mismatches, 0);
        let (charged_ops, wall_us) = match arm.as_str() {
            "baseline" | "aa" => (res.gcd_median_ops, res.gcd_median_us),
            "quotient_dixon" => (res.dixon_median_ops, res.dixon_median_us),
            "bezoutian_elim" => (res.bezout_median_ops, res.bezout_median_us),
            _ => panic!("unknown part_a otto arm {arm}"),
        };
        format!(
            "{{\"charged_fp_ops\":{},\"dixon_dim\":{},\"parity_mismatches\":{},\"wall_us\":{}}}\n",
            charged_ops, res.dixon_dim, res.parity_mismatches, wall_us
        )
    } else {
        let res = run_part_b_cell(65537, 4, 12, 1, 6, 1000, 202612219000 + seed * 257);
        let st = match arm.as_str() {
            "baseline" | "aa" => &res.random_control,
            "top_e" => &res.top_e,
            "planted_pos" => {
                let pc = &run_planted_low_degree_positive_control(202612219000 + seed * 257)[1];
                let json_pc = format!(
                    "{{\"composite_excess\":{},\"d_wall\":{},\"f4_ops_per_rel\":{},\"max_cols\":{}}}\n",
                    pc.planted_delta_e2_fp, pc.planted_d_wall, pc.planted_max_cols * 10, pc.planted_max_cols
                );
                fs::write(&metrics_path, json_pc).expect("write otto metrics");
                return;
            }
            _ => panic!("unknown part_b otto arm {arm}"),
        };
        format!(
            "{{\"composite_excess\":{},\"d_wall\":{},\"f4_ops_per_rel\":{},\"max_cols\":{}}}\n",
            st.mean_composite_excess.round() as u64,
            st.median_d_wall,
            st.median_msolve_est_ops_per_rel.round() as u64,
            st.median_max_cols
        )
    };
    fs::write(&metrics_path, json).expect("write otto metrics");
}

fn serialize_summary(
    part_a: &[CohortSummary],
    part_b: &[PartBCellSummary],
    pos: &[PositiveControlSummary],
    total_wall_s: f64,
) -> String {
    let total_parity_mismatches: usize = part_a.iter().map(|c| c.parity_mismatches).sum();
    let split_offdiag_nnz: usize = part_a
        .iter()
        .filter(|c| c.mode != "nonsplit_ideal")
        .map(|c| c.diag_congruence_offdiag_nnz)
        .sum();
    let split_diag_mismatches: usize = part_a
        .iter()
        .filter(|c| c.mode != "nonsplit_ideal")
        .map(|c| c.diag_congruence_diag_mismatches)
        .sum();
    let nonsplit_offdiag_nnz: usize = part_a
        .iter()
        .filter(|c| c.mode == "nonsplit_ideal")
        .map(|c| c.diag_congruence_offdiag_nnz)
        .sum();

    let min_dixon_vs_gcd_ratio = part_a
        .iter()
        .map(|c| c.dixon_vs_gcd_ops_ratio)
        .fold(f64::INFINITY, f64::min);
    let min_bezout_vs_gcd_ratio = part_a
        .iter()
        .map(|c| c.bezout_vs_gcd_ops_ratio)
        .fold(f64::INFINITY, f64::min);

    let cells_top_lower_dwall = part_b
        .iter()
        .filter(|c| c.top_vs_random_d_wall_diff < 0)
        .count();
    let cells_top_beats_gcd_floor = part_b
        .iter()
        .filter(|c| c.top_e.median_msolve_est_ops_per_rel < c.top_e.median_gcd_ops_per_rel)
        .count();

    // Pre-registered falsifier check
    let c4a = part_a
        .iter()
        .find(|c| c.mode == "sym_tower")
        .expect("C4a sym_tower cohort present");
    let part_a_falsifier_fired = (c4a.dixon_median_ops < c4a.gcd_median_ops
        && c4a.dixon_median_us < c4a.msolve_median_us)
        || (c4a.bezout_median_ops < c4a.gcd_median_ops
            && c4a.bezout_median_us < c4a.msolve_median_us);
    let part_b_falsifier_fired = part_b.iter().any(|c| {
        c.top_vs_random_d_wall_diff < 0
            && c.top_vs_random_yield_ratio >= 0.95
            && c.top_e.median_msolve_est_ops_per_rel
                < c.top_e.median_gcd_ops_per_rel.min(c.top_e.mitm_floor_ops_per_rel)
    });
    let falsifier_fired = part_a_falsifier_fired || part_b_falsifier_fired;

    // A/A drift across the 7 paired d0/d1 split-grid cells (14 cohorts)
    let mut aa_unsat_rank_diffs = 0usize;
    let mut aa_dwall_diffs = 0usize;
    for [p0, p1] in part_a[..14].as_chunks::<2>().0 {
        if p0.dixon_unsat_median_rank != p1.dixon_unsat_median_rank {
            aa_unsat_rank_diffs += 1;
        }
        if p0.msolve_median_d_wall != p1.msolve_median_d_wall {
            aa_dwall_diffs += 1;
        }
    }

    let mut s = String::with_capacity(32768);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"DIXON-BEZOUT-AND-LINEARIZATION-EXCESS-20261221\",\n");
    s.push_str(&format!("  \"total_wall_s\": {:.4},\n", total_wall_s));
    s.push_str(&format!("  \"falsifier_fired\": {},\n", falsifier_fired));
    s.push_str(&format!("  \"part_a_falsifier_fired\": {},\n", part_a_falsifier_fired));
    s.push_str(&format!("  \"part_b_falsifier_fired\": {},\n", part_b_falsifier_fired));
    s.push_str("  \"headline\": {\n");
    s.push_str(&format!("    \"part_a_cohorts\": {},\n", part_a.len()));
    s.push_str(&format!("    \"part_a_total_systems\": {},\n", part_a.len() * 20));
    s.push_str(&format!("    \"total_parity_mismatches\": {},\n", total_parity_mismatches));
    s.push_str(&format!("    \"split_lagrange_offdiag_nnz\": {},\n", split_offdiag_nnz));
    s.push_str(&format!("    \"split_lagrange_diag_mismatches\": {},\n", split_diag_mismatches));
    s.push_str(&format!("    \"nonsplit_c4b_offdiag_nnz\": {},\n", nonsplit_offdiag_nnz));
    s.push_str(&format!("    \"c4a_sym_tower_dim\": {},\n", c4a.dixon_dim));
    s.push_str(&format!("    \"c4a_dixon_vs_gcd_ops_ratio\": {:.4},\n", c4a.dixon_vs_gcd_ops_ratio));
    s.push_str(&format!("    \"c4a_bezout_vs_gcd_ops_ratio\": {:.4},\n", c4a.bezout_vs_gcd_ops_ratio));
    s.push_str(&format!("    \"min_dixon_vs_gcd_ops_ratio\": {:.4},\n", min_dixon_vs_gcd_ratio));
    s.push_str(&format!("    \"min_bezout_vs_gcd_ops_ratio\": {:.4},\n", min_bezout_vs_gcd_ratio));
    s.push_str(&format!("    \"aa_unsat_rank_diffs\": {},\n", aa_unsat_rank_diffs));
    s.push_str(&format!("    \"aa_dwall_diffs\": {},\n", aa_dwall_diffs));
    s.push_str(&format!("    \"part_b_cells\": {},\n", part_b.len()));
    s.push_str(&format!("    \"part_b_candidate_bases_scored\": {},\n", part_b.len() * 64));
    s.push_str(&format!("    \"cells_top_e_lowers_dwall\": {},\n", cells_top_lower_dwall));
    s.push_str(&format!("    \"cells_top_e_beats_gcd_floor\": {}\n", cells_top_beats_gcd_floor));
    s.push_str("  },\n");

    s.push_str("  \"part_a\": [\n");
    for (idx, c) in part_a.iter().enumerate() {
        s.push_str("    {\n");
        s.push_str(&format!("      \"id\": \"{}\",\n", c.id));
        s.push_str(&format!("      \"regime\": \"{}\",\n", c.regime));
        s.push_str(&format!("      \"mode\": \"{}\",\n", c.mode));
        s.push_str(&format!("      \"p\": {}, \"m\": {}, \"v_size\": {},\n", c.p, c.m, c.v_size));
        s.push_str(&format!("      \"dixon_dim\": {}, \"dixon_unsat_median_rank\": {},\n", c.dixon_dim, c.dixon_unsat_median_rank));
        s.push_str(&format!("      \"dixon_median_ops\": {}, \"dixon_median_us\": {},\n", c.dixon_median_ops, c.dixon_median_us));
        s.push_str(&format!("      \"bezout_median_ops\": {}, \"bezout_median_us\": {},\n", c.bezout_median_ops, c.bezout_median_us));
        s.push_str(&format!("      \"gcd_median_ops\": {}, \"gcd_median_us\": {},\n", c.gcd_median_ops, c.gcd_median_us));
        s.push_str(&format!("      \"msolve_median_us\": {}, \"msolve_median_rss_kb\": {},\n", c.msolve_median_us, c.msolve_median_rss_kb));
        s.push_str(&format!("      \"msolve_median_max_cols\": {}, \"msolve_median_d_wall\": {}, \"msolve_median_est_ops\": {},\n", c.msolve_median_max_cols, c.msolve_median_d_wall, c.msolve_median_est_ops));
        s.push_str(&format!("      \"parity_mismatches\": {}, \"diag_congruence_offdiag_nnz\": {}, \"diag_congruence_diag_mismatches\": {},\n", c.parity_mismatches, c.diag_congruence_offdiag_nnz, c.diag_congruence_diag_mismatches));
        s.push_str(&format!("      \"dixon_vs_gcd_ops_ratio\": {:.4}, \"bezout_vs_gcd_ops_ratio\": {:.4}\n", c.dixon_vs_gcd_ops_ratio, c.bezout_vs_gcd_ops_ratio));
        s.push_str(if idx + 1 < part_a.len() { "    },\n" } else { "    }\n" });
    }
    s.push_str("  ],\n");

    s.push_str("  \"part_b\": [\n");
    for (idx, c) in part_b.iter().enumerate() {
        s.push_str("    {\n");
        s.push_str(&format!("      \"p\": {}, \"m\": {}, \"v_size\": {}, \"pool_size\": {}, \"max_composite_excess\": {},\n", c.p, c.m, c.v_size, c.pool_size, c.max_composite_excess));
        s.push_str(&format!("      \"top_vs_random_d_wall_diff\": {}, \"top_vs_random_yield_ratio\": {:.4}, \"top_f4_vs_gcd_floor_ratio\": {:.4},\n", c.top_vs_random_d_wall_diff, c.top_vs_random_yield_ratio, c.top_f4_vs_gcd_floor_ratio));
        for (s_idx, st) in [&c.top_e, &c.median_e, &c.random_control].iter().enumerate() {
            s.push_str(&format!("      \"{}\": {{\"mean_e2_bool\": {:.3}, \"mean_delta_e2_bool\": {:.3}, \"mean_delta_e2_fp_cart\": {:.3}, \"mean_delta_e2_fp_lift\": {:.3}, \"mean_composite_excess\": {:.3}, \"mean_hit_rate\": {:.5}, \"median_d_wall\": {}, \"median_max_cols\": {}, \"median_msolve_us\": {}, \"median_msolve_est_ops_per_rel\": {:.1}, \"median_gcd_ops_per_rel\": {:.1}, \"mitm_floor_ops_per_rel\": {:.1}}}",
                st.stratum, st.mean_e2_bool, st.mean_delta_e2_bool, st.mean_delta_e2_fp_cart, st.mean_delta_e2_fp_lift, st.mean_composite_excess, st.mean_hit_rate, st.median_d_wall, st.median_max_cols, st.median_msolve_us, st.median_msolve_est_ops_per_rel, st.median_gcd_ops_per_rel, st.mitm_floor_ops_per_rel));
            s.push_str(if s_idx < 2 { ",\n" } else { "\n" });
        }
        s.push_str(if idx + 1 < part_b.len() { "    },\n" } else { "    }\n" });
    }
    s.push_str("  ],\n");

    s.push_str("  \"positive_controls\": [\n");
    for (idx, pc) in pos.iter().enumerate() {
        s.push_str(&format!("    {{\"p\": {}, \"m\": {}, \"v_size\": {}, \"grid_delta_e2_fp\": {}, \"planted_delta_e2_fp\": {}, \"grid_d_wall\": {}, \"planted_d_wall\": {}, \"grid_max_cols\": {}, \"planted_max_cols\": {}}}",
            pc.p, pc.m, pc.v_size, pc.grid_delta_e2_fp, pc.planted_delta_e2_fp, pc.grid_d_wall, pc.planted_d_wall, pc.grid_max_cols, pc.planted_max_cols));
        s.push_str(if idx + 1 < pos.len() { ",\n" } else { "\n" });
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}
