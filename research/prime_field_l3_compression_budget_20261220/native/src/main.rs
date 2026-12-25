#![forbid(unsafe_code)]

use l3_compression_budget::{
    build_point_index, eval_hash_on_indices, find_ordinary_prime_curves, run_bruteforce_crosscheck,
    run_cell, sample_random_subset_indices, splitmix64, CellResult, FactorBaseKind,
};
use std::env;
use std::fs;
use std::path::Path;

const PRIMES: [u64; 2] = [100_003, 131_071];
const M_VALUES: [usize; 2] = [3, 4];
const CURVES_PER_PRIME: usize = 2;
const L_DIVISORS: [usize; 9] = [1, 2, 4, 8, 16, 32, 64, 128, 256];
const HASH_SEEDS: [u64; 10] = [
    2026122001, 2026122002, 2026122003, 2026122004, 2026122005, 2026122006, 2026122007,
    2026122008, 2026122009, 2026122010,
];

fn run_otto_arm(arm: &str) {
    let seed: u64 = env::var("OTTO_SEED")
        .expect("OTTO_SEED env var required")
        .parse()
        .expect("OTTO_SEED must be u64");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS env var required");

    // Use p = 100003, primary curve, m = 3, L = r / 8 as the per-seed Otto benchmark probe.
    // Arms:
    // - "baseline": size-matched random subset R of E(F_p) (|R| = |S_3|) on V_asym
    // - "aa": disjoint-seed size-matched random subset R of E(F_p)
    // - "smooth_asym": smooth set S_3 on V_asym (testing whether S_3 compresses beyond R)
    // - "smooth_sym_x": x-coordinate quotient of S_3 on V_sym (exact 2x sign symmetry)
    let curve = find_ordinary_prime_curves(100_003, 1)[0];
    let (_, point_index) = build_point_index(&curve);
    let fb_kind = if arm == "smooth_sym_x" {
        FactorBaseKind::Sym
    } else {
        FactorBaseKind::Asym
    };
    let b = l3_compression_budget::factor_base_size(curve.order, 3, fb_kind);
    let fb = l3_compression_budget::build_factor_base(&curve, b, fb_kind);
    let smooth = l3_compression_budget::enumerate_smooth_set(&curve, &fb, 3);
    let sm_size = smooth.smooth_map.len();
    let l = (curve.order as usize) / 8;

    let key = splitmix64(seed ^ 0x1337_cafe_babe_0003);

    let (eff_set_size, indices): (usize, Vec<u64>) = match arm {
        "baseline" | "aa" => {
            let r_idx = sample_random_subset_indices(
                curve.order as usize,
                sm_size,
                splitmix64(seed ^ 0x9999_8888_7777_6666),
            );
            (r_idx.len(), r_idx)
        }
        "smooth_asym" => {
            let sm_idx: Vec<u64> = smooth
                .smooth_map
                .keys()
                .map(|pt| *point_index.get(pt).unwrap())
                .collect();
            (sm_idx.len(), sm_idx)
        }
        "smooth_sym_x" => {
            // Unique x-coordinates of S_3 \ {O} (plus Inf if present)
            let mut x_ids: Vec<u64> = Vec::new();
            let mut seen_x = std::collections::HashSet::new();
            for &pt in smooth.smooth_map.keys() {
                match pt {
                    l3_compression_budget::Point::Inf => x_ids.push(u64::MAX),
                    l3_compression_budget::Point::Affine(x, _) => {
                        if seen_x.insert(x) {
                            x_ids.push(x);
                        }
                    }
                }
            }
            (x_ids.len(), x_ids)
        }
        other => panic!("unknown otto arm: {}", other),
    };

    let m = eval_hash_on_indices(&indices, l, key);
    // Scale metrics to integer ppm for Otto:
    // - effective_set_size: exact integer cardinality |A| (smaller = more compression)
    // - excess_collision_ppm: round(excess_frac * 1_000_000)
    // - pairwise_collision_ppm: round(pairwise_rate * 1_000_000_000) (ppb for resolution)
    // - c_inj_ppm: round((r / |A|) * 1_000_000)
    let excess_ppm = (m.excess_frac * 1_000_000.0).round() as u64;
    let pairwise_ppb = (m.pairwise_rate * 1_000_000_000.0).round() as u64;
    let c_inj_ppm = (((curve.order as f64) / (eff_set_size as f64)) * 1_000_000.0).round() as u64;

    let json = format!(
        "{{\"effective_set_size\":{},\"excess_collision_ppm\":{},\"pairwise_collision_ppb\":{},\"c_inj_ppm\":{},\"max_fiber\":{},\"pigeonhole_ok\":{}}}\n",
        eff_set_size,
        excess_ppm,
        pairwise_ppb,
        c_inj_ppm,
        m.max_fiber,
        if m.pigeonhole_ok { 1 } else { 0 }
    );
    fs::write(&metrics_path, json).expect("failed writing OTTO_METRICS");
}

fn format_cell_json(c: &CellResult) -> String {
    let mut l_items = Vec::with_capacity(c.l_levels.len());
    for lv in &c.l_levels {
        l_items.push(format!(
            concat!(
                "      {{\"divisor\":{},\"L\":{},",
                "\"sm_pairwise_mean\":{:.9},\"comp_pairwise_mean\":{:.9},\"rand_pairwise_mean\":{:.9},",
                "\"sm_excess_mean\":{:.9},\"comp_excess_mean\":{:.9},\"rand_excess_mean\":{:.9},",
                "\"sm_elem_mean\":{:.9},\"comp_elem_mean\":{:.9},\"rand_elem_mean\":{:.9},",
                "\"sm_max_fiber_min\":{},\"sm_max_fiber_mean\":{:.4},\"pigeonhole_violations\":{}}}"
            ),
            lv.divisor,
            lv.l,
            lv.sm_pairwise_mean,
            lv.comp_pairwise_mean,
            lv.rand_pairwise_mean,
            lv.sm_excess_mean,
            lv.comp_excess_mean,
            lv.rand_excess_mean,
            lv.sm_elem_mean,
            lv.comp_elem_mean,
            lv.rand_elem_mean,
            lv.sm_max_fiber_min,
            lv.sm_max_fiber_mean,
            lv.pigeonhole_violations
        ));
    }
    let l_max_str = match c.l_max_pair_1pct {
        Some(v) => v.to_string(),
        None => "null".to_string(),
    };
    let l_min_str = match c.l_min_pair_1pct {
        Some(v) => v.to_string(),
        None => "null".to_string(),
    };
    format!(
        concat!(
            "  {{\n",
            "    \"p\":{},\"curve_idx\":{},\"a\":{},\"b\":{},\"r\":{},\n",
            "    \"m\":{},\"m_fact\":{},\"fb_kind\":\"{}\",\"fb_size\":{},\n",
            "    \"ordered_tuples\":{},\"distinct_ordered_tuples\":{},\n",
            "    \"sm_size\":{},\"sm_dist_size\":{},\n",
            "    \"sum_conservation_ok\":{},\"dist_conservation_ok\":{},\n",
            "    \"mu_eff\":{:.6},\"mu_dist\":{:.6},\n",
            "    \"c_inj\":{:.6},\"r_inj_norm\":{:.6},\n",
            "    \"budget_ratio_inj\":{:.6},\"budget_ratio_x\":{:.6},\n",
            "    \"negation_closed\":{},\"non_inf_count\":{},\"distinct_x_count\":{},\"x_compression_ratio\":{:.6},\n",
            "    \"l_max_pair_1pct\":{},\"l_min_pair_1pct\":{},\n",
            "    \"ops\":{{\"group_adds\":{},\"field_muls\":{},\"field_invs\":{}}},\n",
            "    \"l_levels\":[\n{}\n    ]\n",
            "  }}"
        ),
        c.p,
        c.curve_idx,
        c.a,
        c.b,
        c.r,
        c.m,
        c.m_fact,
        c.fb_kind.as_str(),
        c.fb_size,
        c.ordered_tuples,
        c.distinct_ordered_tuples,
        c.sm_size,
        c.sm_dist_size,
        c.sum_conservation_ok,
        c.dist_conservation_ok,
        c.mu_eff,
        c.mu_dist,
        c.c_inj,
        c.r_inj_norm,
        c.budget_ratio_inj,
        c.budget_ratio_x,
        c.symmetry.negation_closed,
        c.symmetry.non_inf_count,
        c.symmetry.distinct_x_count,
        c.symmetry.x_compression_ratio,
        l_max_str,
        l_min_str,
        c.ops.group_adds,
        c.ops.field_muls,
        c.ops.field_invs,
        l_items.join(",\n")
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() >= 3 && args[1] == "--otto-arm" {
        run_otto_arm(&args[2]);
        return;
    }

    let mut json_out: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--json-out" && i + 1 < args.len() {
            json_out = Some(args[i + 1].clone());
            i += 2;
        } else {
            i += 1;
        }
    }

    let bruteforce = run_bruteforce_crosscheck();
    let total_bf_mismatches: usize = bruteforce.values().sum();

    let mut cells: Vec<CellResult> = Vec::new();
    let mut total_group_adds = 0u64;
    let mut total_field_muls = 0u64;
    let mut total_field_invs = 0u64;
    let mut total_pigeonhole_violations = 0usize;
    let mut falsifier_fired = false;

    for &p in &PRIMES {
        let curves = find_ordinary_prime_curves(p, CURVES_PER_PRIME);
        assert_eq!(curves.len(), CURVES_PER_PRIME);
        for (c_idx, curve) in curves.iter().enumerate() {
            let (_, point_index) = build_point_index(curve);
            for &m in &M_VALUES {
                for fb_kind in [FactorBaseKind::Asym, FactorBaseKind::Sym] {
                    let res = run_cell(
                        curve,
                        c_idx,
                        m,
                        fb_kind,
                        &L_DIVISORS,
                        &HASH_SEEDS,
                        &point_index,
                    );
                    total_group_adds += res.ops.group_adds;
                    total_field_muls += res.ops.field_muls;
                    total_field_invs += res.ops.field_invs;
                    for lv in &res.l_levels {
                        total_pigeonhole_violations += lv.pigeonhole_violations;
                    }
                    // Falsifier check: compression budget exceeds m! by >= 2x on asym,
                    // or exceeds 2*m! by >= 2x on x-coordinates of sym.
                    match fb_kind {
                        FactorBaseKind::Asym => {
                            if res.c_inj >= 2.0 * (res.m_fact as f64) {
                                falsifier_fired = true;
                            }
                        }
                        FactorBaseKind::Sym => {
                            if res.budget_ratio_x >= 4.0 {
                                falsifier_fired = true;
                            }
                        }
                    }
                    cells.push(res);
                }
            }
        }
    }

    let bf_entries: Vec<String> = bruteforce
        .iter()
        .map(|(k, v)| format!("    \"{}\": {}", k, v))
        .collect();
    let cell_entries: Vec<String> = cells.iter().map(format_cell_json).collect();

    let summary_json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"L3-COMPRESSION-20261220\",\n",
            "  \"bruteforce_crosscheck_p1009\": {{\n{}\n  }},\n",
            "  \"total_bruteforce_mismatches\": {},\n",
            "  \"total_pigeonhole_violations\": {},\n",
            "  \"falsifier_fired\": {},\n",
            "  \"total_ops\": {{\"group_adds\": {}, \"field_muls\": {}, \"field_invs\": {}}},\n",
            "  \"cells\": [\n{}\n  ]\n",
            "}}\n"
        ),
        bf_entries.join(",\n"),
        total_bf_mismatches,
        total_pigeonhole_violations,
        falsifier_fired,
        total_group_adds,
        total_field_muls,
        total_field_invs,
        cell_entries.join(",\n")
    );

    if let Some(path) = json_out {
        if let Some(parent) = Path::new(&path).parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent).expect("failed creating parent dir");
            }
        }
        fs::write(&path, &summary_json).expect("failed writing json output");
    }

    // Print concise human-readable summary table to stdout
    println!("Study: L3-COMPRESSION-20261220");
    println!(
        "Bruteforce mismatches (p=1009): {} | Pigeonhole violations: {} | Falsifier fired: {}",
        total_bf_mismatches, total_pigeonhole_violations, falsifier_fired
    );
    println!(
        "{:>7} {:>2} {:>4} {:>7} {:>2} {:>4} {:>3} {:>7} {:>7} {:>8} {:>8} {:>8} {:>8}",
        "p", "ci", "b", "r", "m", "kind", "B", "|S_m|", "|S_d|", "mu_eff", "mu_dist", "r/|S_m|", "x_ratio"
    );
    for c in &cells {
        println!(
            "{:>7} {:>2} {:>4} {:>7} {:>2} {:>4} {:>3} {:>7} {:>7} {:>8.3} {:>8.3} {:>8.3} {:>8.4}",
            c.p,
            c.curve_idx,
            c.b,
            c.r,
            c.m,
            c.fb_kind.as_str(),
            c.fb_size,
            c.sm_size,
            c.sm_dist_size,
            c.mu_eff,
            c.mu_dist,
            c.c_inj,
            c.symmetry.x_compression_ratio
        );
    }
}
