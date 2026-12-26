#![forbid(unsafe_code)]

mod agscore;
mod fp;
mod homotopy;
mod poly;

use std::env;
use std::fs;
use std::time::Instant;

use agscore::{
    compute_quad_char_semaev_multiplicities, compute_weierstrass_proximity_multiplicities,
    extract_m3_message_roots, run_line_subcode_calibration, run_part_b_cell,
    verify_m3_roots_against_factor_base, weighted_gs_interpolate, AgArmMetrics, AgCellSummary,
};
use fp::{
    sample_factor_base_and_targets, select_prime_order_curve, FpCounter, SplitMix64,
};
use homotopy::{
    direct_mitm_point_join, evaluate_rational_s2_cover, moving_interp_step_homotopy_target,
    run_part_a_cell, HomotopyCellSummary, RationalS2Metrics,
};

const ROOT_SEED: u64 = 2_026_122_101;

fn format_ag_arm_json(m: &AgArmMetrics, indent: &str) -> String {
    let ops_per_rel = if m.valid_relations > 0 {
        format!("{:.4}", (m.total_ops as f64) / (m.valid_relations as f64))
    } else {
        "null".to_string()
    };
    format!(
        "{{\n{indent}  \"total_ops\": {},\n{indent}  \"interp_ops\": {},\n{indent}  \"root_extract_ops\": {},\n{indent}  \"verify_ops\": {},\n{indent}  \"dw\": {},\n{indent}  \"l\": {},\n{indent}  \"system_eqs\": {},\n{indent}  \"system_dim\": {},\n{indent}  \"strict_score_passes\": {},\n{indent}  \"total_extracted_roots\": {},\n{indent}  \"spurious_roots\": {},\n{indent}  \"valid_relations\": {},\n{indent}  \"ops_per_valid_relation\": {}\n{indent}}}",
        m.total_ops,
        m.interp_ops,
        m.root_extract_ops,
        m.verify_ops,
        m.dw,
        m.l,
        m.system_eqs,
        m.system_dim,
        m.strict_score_passes,
        m.total_extracted_roots,
        m.spurious_roots,
        m.valid_relations,
        ops_per_rel
    )
}

fn format_part_a_cell_json(c: &HomotopyCellSummary) -> String {
    let k_entries: Vec<String> = c
        .fixed_series
        .t1_valid_branches_by_k
        .iter()
        .map(|&(k, val, mdeg)| {
            format!(
                "{{\"k\": {}, \"valid_on_e1\": {}, \"max_deg\": {}}}",
                k, val, mdeg
            )
        })
        .collect();
    let direct_ops_rel = if c.direct_valid_relations > 0 {
        format!(
            "{:.4}",
            (c.direct_total_ops as f64) / (c.direct_valid_relations as f64)
        )
    } else {
        "null".to_string()
    };
    let m1_ops_rel = if c.homotopy_m1_valid_relations > 0 {
        format!(
            "{:.4}",
            (c.homotopy_m1_total_ops as f64) / (c.homotopy_m1_valid_relations as f64)
        )
    } else {
        "null".to_string()
    };
    let m4_ops_rel = if c.homotopy_m4_valid_relations > 0 {
        format!(
            "{:.4}",
            (c.homotopy_m4_total_ops as f64) / (c.homotopy_m4_valid_relations as f64)
        )
    } else {
        "null".to_string()
    };
    format!(
        "    {{\n      \"p\": {},\n      \"curve_a\": {},\n      \"curve_b\": {},\n      \"curve_order\": {},\n      \"b_size\": {},\n      \"targets\": {},\n      \"direct_total_ops\": {},\n      \"direct_aa_total_ops\": {},\n      \"direct_valid_relations\": {},\n      \"direct_ops_per_relation\": {},\n      \"homotopy_m1_total_ops\": {},\n      \"homotopy_m1_valid_relations\": {},\n      \"homotopy_m1_ops_per_relation\": {},\n      \"homotopy_m4_total_ops\": {},\n      \"homotopy_m4_valid_relations\": {},\n      \"homotopy_m4_ops_per_relation\": {},\n      \"t0_additive_triples\": {},\n      \"t0_cusp_s3_violations\": {},\n      \"t0_additive_surviving_t1\": {},\n      \"e1_homogeneous_triples\": {},\n      \"also_t0_triples\": {},\n      \"identically_t_zero_triples\": {},\n      \"total_distinct_pairs\": {},\n      \"qr_lifted_pairs\": {},\n      \"series_mod_tk_exact_branches\": {},\n      \"total_lifted_branches_per_k\": {},\n      \"ode_tp_zero_denom_hits\": {},\n      \"ode_matches_newton_below_p\": {},\n      \"t1_valid_by_k\": [{}]\n    }}",
        c.p,
        c.curve_a,
        c.curve_b,
        c.curve_order,
        c.b_size,
        c.targets,
        c.direct_total_ops,
        c.direct_aa_total_ops,
        c.direct_valid_relations,
        direct_ops_rel,
        c.homotopy_m1_total_ops,
        c.homotopy_m1_valid_relations,
        m1_ops_rel,
        c.homotopy_m4_total_ops,
        c.homotopy_m4_valid_relations,
        m4_ops_rel,
        c.t0_additive_triples,
        c.t0_cusp_s3_violations,
        c.t0_additive_surviving_t1,
        c.fixed_series.e1_homogeneous_triples,
        c.fixed_series.also_t0_triples,
        c.fixed_series.identically_t_zero_triples,
        c.fixed_series.total_distinct_pairs,
        c.fixed_series.qr_lifted_pairs,
        c.fixed_series.series_mod_tk_exact_branches,
        c.fixed_series.total_lifted_branches_per_k,
        c.fixed_series.ode_tp_zero_denom_hits,
        c.fixed_series.ode_matches_newton_below_p,
        k_entries.join(", ")
    )
}

fn format_rat_s2_json(m: &RationalS2Metrics) -> String {
    let q0_d: Vec<String> = m.q0_degrees_k1_to_5.iter().map(|d| d.to_string()).collect();
    let q1_d: Vec<String> = m.q1_degrees_k1_to_4.iter().map(|d| d.to_string()).collect();
    format!(
        "    {{\n      \"p\": {},\n      \"curve_order\": {},\n      \"q0_degrees_k1_to_5\": [{}],\n      \"q1_degrees_k1_to_4\": [{}],\n      \"planted_section_relations_tested\": {},\n      \"planted_section_relations_valid_s1\": {},\n      \"ops_per_section_pair_branch\": {},\n      \"novel_relations_outside_section_span\": {}\n    }}",
        m.p,
        m.curve_order,
        q0_d.join(", "),
        q1_d.join(", "),
        m.planted_section_relations_tested,
        m.planted_section_relations_valid_s1,
        m.ops_per_section_pair_branch,
        m.novel_relations_outside_section_span
    )
}

fn format_part_b_cell_json(c: &AgCellSummary) -> String {
    let direct_ops_rel = if c.direct_valid_relations > 0 {
        format!(
            "{:.4}",
            (c.direct_total_ops as f64) / (c.direct_valid_relations as f64)
        )
    } else {
        "null".to_string()
    };
    format!(
        "    {{\n      \"p\": {},\n      \"curve_a\": {},\n      \"curve_b\": {},\n      \"curve_order\": {},\n      \"n_size\": {},\n      \"targets\": {},\n      \"direct_total_ops\": {},\n      \"direct_aa_total_ops\": {},\n      \"direct_valid_relations\": {},\n      \"direct_ops_per_relation\": {},\n      \"b1_quad_char\": {},\n      \"b2_weierstrass\": {},\n      \"b3_uniform_gs\": {},\n      \"b4_oracle_controls_tested\": {},\n      \"b4_oracle_controls_recovered\": {},\n      \"b4_oracle_metrics\": {}\n    }}",
        c.p,
        c.curve_a,
        c.curve_b,
        c.curve_order,
        c.n_size,
        c.targets,
        c.direct_total_ops,
        c.direct_aa_total_ops,
        c.direct_valid_relations,
        direct_ops_rel,
        format_ag_arm_json(&c.b1_quad_char, "      "),
        format_ag_arm_json(&c.b2_weierstrass, "      "),
        format_ag_arm_json(&c.b3_uniform_gs, "      "),
        c.b4_oracle_controls_tested,
        c.b4_oracle_controls_recovered,
        format_ag_arm_json(&c.b4_oracle_metrics, "      ")
    )
}

/// Otto single-seed runner emitting integer JSON metrics to stdout:
/// `homotopy-agscore --otto-arm <arm> --otto-seed <seed>`
fn run_otto_arm(arm: &str, seed: u64) -> String {
    match arm {
        "part_a_direct_join" | "part_a_homotopy_m1" | "part_a_homotopy_m4" => {
            let primes = [1009u64, 16411, 65537];
            let p = primes[(seed as usize) % primes.len()];
            let b_size = 24usize;
            let cell_seed = ROOT_SEED
                ^ (p.wrapping_mul(1_315_423_911))
                ^ (seed.wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let curve = select_prime_order_curve(p, cell_seed, 73, None, None);
            let (fb, targets) = sample_factor_base_and_targets(&curve, b_size, 8, cell_seed ^ 0xA5A5);
            let ctx = FpCounter::new(p);
            let mut rel_count = 0usize;
            for &rt in &targets {
                if arm == "part_a_direct_join" {
                    rel_count += direct_mitm_point_join(&curve, &fb, rt, &ctx).len();
                } else {
                    let steps = if arm == "part_a_homotopy_m1" { 1 } else { 4 };
                    rel_count +=
                        moving_interp_step_homotopy_target(&curve, &fb, rt, steps, &ctx)
                            .0
                            .len();
                }
            }
            let ops_per_rel_or_cap = if rel_count > 0 {
                ctx.ops() / (rel_count as u64)
            } else {
                ctx.ops() * 2
            };
            format!(
                "{{\"charged_fp_ops\": {}, \"valid_relations\": {}, \"ops_per_rel_capped\": {}}}",
                ctx.ops(), rel_count, ops_per_rel_or_cap
            )
        }
        "part_b_direct_join" | "part_b_quad_char" | "part_b_weierstrass" | "part_b_oracle_pos" => {
            let primes = [257u64, 1009, 4099];
            let p = primes[(seed as usize) % primes.len()];
            let n_size = 16usize;
            let cell_seed = (ROOT_SEED.wrapping_add(997))
                ^ (p.wrapping_mul(2_654_435_761))
                ^ (seed.wrapping_mul(0xBF58_476D_1CE4_E5B9));
            let curve = select_prime_order_curve(p, cell_seed, 89, None, None);
            let (fb, targets) = sample_factor_base_and_targets(&curve, n_size, 6, cell_seed ^ 0x5A5A);
            let mut signed_fb = Vec::with_capacity(2 * n_size);
            for (idx, &pt) in fb.iter().enumerate() {
                signed_fb.push((pt, idx, 1i8));
                signed_fb.push((curve.neg_point_uncounted(pt), idx, -1i8));
            }
            let ctx = FpCounter::new(p);
            let mut rng = SplitMix64::new(cell_seed ^ 0x7777);
            let mut rel_count = 0usize;
            if arm == "part_b_direct_join" {
                for &rt in &targets {
                    rel_count += direct_mitm_point_join(&curve, &fb, rt, &ctx).len();
                }
            } else if arm == "part_b_oracle_pos" {
                let mut plant_rng = SplitMix64::new(cell_seed ^ 0xCAFE);
                let mut done = 0usize;
                while done < 6 {
                    let i1 = (plant_rng.next_u64() as usize) % n_size;
                    let i2 = (plant_rng.next_u64() as usize) % n_size;
                    let i3 = (plant_rng.next_u64() as usize) % n_size;
                    if i1 == i2 || i2 == i3 || i1 == i3 {
                        continue;
                    }
                    let tmp = FpCounter::new(p);
                    let rt = {
                        let s12 = curve.add(fb[i1], fb[i2], &tmp);
                        curve.add(s12, fb[i3], &tmp)
                    };
                    if rt.inf || rt.y == 0 || fb.iter().any(|bp| bp.x == rt.x) {
                        continue;
                    }
                    done += 1;
                    let mut mults = vec![0usize; 2 * n_size];
                    mults[2 * i1] = 3;
                    mults[2 * i2] = 3;
                    mults[2 * i3] = 3;
                    let neg_r = curve.neg_point_uncounted(rt);
                    let mut pts_words = vec![(neg_r, ctx.neg(ctx.sqr(neg_r.x)), 3usize)];
                    for &bi in &[i1, i2, i3] {
                        let pt = fb[bi];
                        pts_words.push((pt, ctx.neg(ctx.sqr(pt.x)), 3));
                    }
                    if let Some(interp) = weighted_gs_interpolate(&curve, &pts_words, 3, 11, 3, &ctx) {
                        let roots = extract_m3_message_roots(&curve, rt, &interp, &mut rng, &ctx);
                        let rels = verify_m3_roots_against_factor_base(
                            &curve,
                            &fb,
                            &signed_fb,
                            rt,
                            &roots,
                            &ctx,
                        );
                        rel_count += rels.len();
                    }
                }
            } else {
                for &rt in &targets {
                    let mults = if arm == "part_b_quad_char" {
                        compute_quad_char_semaev_multiplicities(&curve, &fb, &signed_fb, rt, &ctx)
                    } else {
                        compute_weierstrass_proximity_multiplicities(&curve, &fb, &signed_fb, rt, &ctx)
                    };
                    let neg_r = curve.neg_point_uncounted(rt);
                    let mut pts_words = vec![(neg_r, ctx.neg(ctx.sqr(neg_r.x)), 3usize)];
                    for (idx, &(pt, _, _)) in signed_fb.iter().enumerate() {
                        if mults[idx] > 0 {
                            pts_words.push((pt, ctx.neg(ctx.sqr(pt.x)), mults[idx]));
                        }
                    }
                    if let Some(interp) = weighted_gs_interpolate(&curve, &pts_words, 3, 11, 3, &ctx) {
                        let roots = extract_m3_message_roots(&curve, rt, &interp, &mut rng, &ctx);
                        let rels = verify_m3_roots_against_factor_base(
                            &curve,
                            &fb,
                            &signed_fb,
                            rt,
                            &roots,
                            &ctx,
                        );
                        rel_count += rels.len();
                    }
                }
            }
            let ops_per_rel_or_cap = if rel_count > 0 {
                ctx.ops() / (rel_count as u64)
            } else {
                ctx.ops() * 2
            };
            format!(
                "{{\"charged_fp_ops\": {}, \"valid_relations\": {}, \"ops_per_rel_capped\": {}}}",
                ctx.ops(), rel_count, ops_per_rel_or_cap
            )
        }
        _ => panic!("unknown otto arm: {arm}"),
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut otto_seed: Option<u64> = None;

    let mut idx = 1usize;
    while idx < args.len() {
        match args[idx].as_str() {
            "--out" => {
                out_path = Some(args[idx + 1].clone());
                idx += 2;
            }
            "--otto-arm" => {
                otto_arm = Some(args[idx + 1].clone());
                idx += 2;
            }
            "--otto-seed" => {
                otto_seed = Some(args[idx + 1].parse().expect("valid u64 seed"));
                idx += 2;
            }
            other => panic!("unexpected CLI argument: {other}"),
        }
    }

    if let Some(arm) = otto_arm {
        let seed = otto_seed.expect("--otto-seed required with --otto-arm");
        println!("{}", run_otto_arm(&arm, seed));
        return;
    }

    let t_start = Instant::now();
    let part_a_primes = [101u64, 151, 1009, 16411, 65537];
    let part_a_bs = [8usize, 16, 24, 32];
    let k_orders = [8usize, 16, 32, 64];

    let mut part_a_cells = Vec::new();
    let mut rat_s2_summaries = Vec::new();
    for &p in &part_a_primes {
        let s2_seed = ROOT_SEED ^ (p.wrapping_mul(0xC05E_1234));
        rat_s2_summaries.push(evaluate_rational_s2_cover(p, s2_seed, 16));
        for &b_size in &part_a_bs {
            part_a_cells.push(run_part_a_cell(p, b_size, 16, ROOT_SEED, &k_orders));
        }
    }

    let part_b_primes = [101u64, 257, 1009, 4099];
    let part_b_ns = [12usize, 16, 24, 32];
    let mut line_calibrations = Vec::new();
    let mut part_b_cells = Vec::new();
    for &p in &part_b_primes {
        let base_seed = (ROOT_SEED.wrapping_add(997)) ^ (p.wrapping_mul(2_654_435_761));
        let exact_f101 = if p == 101 { Some(107) } else { None };
        let cal_curve = select_prime_order_curve(p, base_seed, 89, exact_f101, None);
        line_calibrations.push(run_line_subcode_calibration(&cal_curve));
        for &n_size in &part_b_ns {
            part_b_cells.push(run_part_b_cell(p, n_size, 12, 4, ROOT_SEED));
        }
    }

    // Aggregate headline statistics across held-out primes for Part A and Part B
    let mut a_held_direct_ops = 0u64;
    let mut a_held_direct_aa_ops = 0u64;
    let mut a_held_direct_rels = 0usize;
    let mut a_held_m1_ops = 0u64;
    let mut a_held_m1_rels = 0usize;
    let mut a_held_m4_ops = 0u64;
    let mut a_held_m4_rels = 0usize;
    let mut a_ident_t_triples_total = 0usize;
    let mut a_cusp_s3_violations_total = 0usize;
    let mut a_held_k64_lifted = 0usize;
    let mut a_held_k64_valid_t1 = 0usize;

    for cell in &part_a_cells {
        a_ident_t_triples_total += cell.fixed_series.identically_t_zero_triples;
        a_cusp_s3_violations_total += cell.t0_cusp_s3_violations;
        if cell.p >= 1009 {
            a_held_direct_ops += cell.direct_total_ops;
            a_held_direct_aa_ops += cell.direct_aa_total_ops;
            a_held_direct_rels += cell.direct_valid_relations;
            a_held_m1_ops += cell.homotopy_m1_total_ops;
            a_held_m1_rels += cell.homotopy_m1_valid_relations;
            a_held_m4_ops += cell.homotopy_m4_total_ops;
            a_held_m4_rels += cell.homotopy_m4_valid_relations;
            a_held_k64_lifted += cell.fixed_series.total_lifted_branches_per_k;
            if let Some(&(_, v, _)) = cell
                .fixed_series
                .t1_valid_branches_by_k
                .iter()
                .find(|&&(k, _, _)| k == 64)
            {
                a_held_k64_valid_t1 += v;
            }
        }
    }

    let mut b_held_direct_ops = 0u64;
    let mut b_held_direct_aa_ops = 0u64;
    let mut b_held_direct_rels = 0usize;
    let mut b_held_b1_ops = 0u64;
    let mut b_held_b1_rels = 0usize;
    let mut b_held_b2_ops = 0u64;
    let mut b_held_b2_rels = 0usize;
    let mut b_held_b3_strict_passes = 0usize;
    let mut b_held_b3_ops = 0u64;
    let mut b_held_b3_rels = 0usize;
    let mut b_oracle_tested_total = 0usize;
    let mut b_oracle_recovered_total = 0usize;

    for cell in &part_b_cells {
        b_oracle_tested_total += cell.b4_oracle_controls_tested;
        b_oracle_recovered_total += cell.b4_oracle_controls_recovered;
        if cell.p >= 257 {
            b_held_direct_ops += cell.direct_total_ops;
            b_held_direct_aa_ops += cell.direct_aa_total_ops;
            b_held_direct_rels += cell.direct_valid_relations;
            b_held_b1_ops += cell.b1_quad_char.total_ops;
            b_held_b1_rels += cell.b1_quad_char.valid_relations;
            b_held_b2_ops += cell.b2_weierstrass.total_ops;
            b_held_b2_rels += cell.b2_weierstrass.valid_relations;
            b_held_b3_strict_passes += cell.b3_uniform_gs.strict_score_passes;
            b_held_b3_ops += cell.b3_uniform_gs.total_ops;
            b_held_b3_rels += cell.b3_uniform_gs.valid_relations;
        }
    }

    let a_direct_opr = (a_held_direct_ops as f64) / (a_held_direct_rels.max(1) as f64);
    let a_m1_opr = if a_held_m1_rels > 0 {
        (a_held_m1_ops as f64) / (a_held_m1_rels as f64)
    } else {
        f64::INFINITY
    };
    let a_m4_opr = if a_held_m4_rels > 0 {
        (a_held_m4_ops as f64) / (a_held_m4_rels as f64)
    } else {
        f64::INFINITY
    };
    let a_m1_ratio = a_m1_opr / a_direct_opr;
    let a_m4_ratio = if a_m4_opr.is_finite() {
        format!("{:.4}", a_m4_opr / a_direct_opr)
    } else {
        "null".to_string()
    };
    let a_aa_ratio = (a_held_direct_aa_ops as f64) / (a_held_direct_ops as f64);

    let b_direct_opr = (b_held_direct_ops as f64) / (b_held_direct_rels.max(1) as f64);
    let b_b1_ratio = if b_held_b1_rels > 0 {
        format!(
            "{:.4}",
            ((b_held_b1_ops as f64) / (b_held_b1_rels as f64)) / b_direct_opr
        )
    } else {
        "null".to_string()
    };
    let b_b2_ratio = if b_held_b2_rels > 0 {
        format!(
            "{:.4}",
            ((b_held_b2_ops as f64) / (b_held_b2_rels as f64)) / b_direct_opr
        )
    } else {
        "null".to_string()
    };
    let b_aa_ratio = (b_held_direct_aa_ops as f64) / (b_held_direct_ops as f64);

    let falsifier_part_a_fired =
        (a_held_m1_rels > 0 && a_m1_opr < a_direct_opr) || (a_held_m4_rels > 0 && a_m4_opr < a_direct_opr);
    let falsifier_part_b_fired = (b_held_b1_rels > 0
        && ((b_held_b1_ops as f64) / (b_held_b1_rels as f64)) < b_direct_opr)
        || (b_held_b2_rels > 0
            && ((b_held_b2_ops as f64) / (b_held_b2_rels as f64)) < b_direct_opr)
        || (b_held_b3_strict_passes > 0
            && b_held_b3_rels > 0
            && ((b_held_b3_ops as f64) / (b_held_b3_rels as f64)) < b_direct_opr);
    let falsifier_fired = falsifier_part_a_fired || falsifier_part_b_fired;

    let wall_s = t_start.elapsed().as_secs_f64();

    let cal_json: Vec<String> = line_calibrations
        .iter()
        .map(|c| {
            format!(
                "    {{\"p\": {}, \"curve_order\": {}, \"nonzero_words\": {}, \"splitting_nonzero_words\": {}, \"nonsplitting_nonzero_words\": {}, \"min_full_pass_root_list_size\": {}}}",
                c.p,
                c.curve_order,
                c.nonzero_words,
                c.splitting_nonzero_words,
                c.nonsplitting_nonzero_words,
                c.min_full_pass_root_list_size
            )
        })
        .collect();
    let a_cells_json: Vec<String> = part_a_cells.iter().map(format_part_a_cell_json).collect();
    let rat_s2_json: Vec<String> = rat_s2_summaries.iter().map(format_rat_s2_json).collect();
    let b_cells_json: Vec<String> = part_b_cells.iter().map(format_part_b_cell_json).collect();

    let json = format!(
        "{{\n  \"study_id\": \"HOMOTOPY-AND-AGSCORE-SEMAEV-20261221\",\n  \"root_seed\": {},\n  \"wall_seconds\": {:.4},\n  \"falsifier_fired\": {},\n  \"falsifier_part_a_fired\": {},\n  \"falsifier_part_b_fired\": {},\n  \"headline\": {{\n    \"part_a_heldout_direct_ops\": {},\n    \"part_a_heldout_direct_relations\": {},\n    \"part_a_heldout_direct_ops_per_rel\": {:.4},\n    \"part_a_heldout_homotopy_m1_ops\": {},\n    \"part_a_heldout_homotopy_m1_relations\": {},\n    \"part_a_heldout_homotopy_m1_over_direct_ratio\": {:.4},\n    \"part_a_heldout_homotopy_m4_ops\": {},\n    \"part_a_heldout_homotopy_m4_relations\": {},\n    \"part_a_heldout_homotopy_m4_over_direct_ratio\": {},\n    \"part_a_aa_ops_ratio\": {:.6},\n    \"part_a_identically_t_zero_triples\": {},\n    \"part_a_cusp_s3_violations\": {},\n    \"part_a_heldout_k64_lifted_branches\": {},\n    \"part_a_heldout_k64_valid_t1_branches\": {},\n    \"part_b_f101_splitting_nonzero_words\": {},\n    \"part_b_f101_nonsplitting_nonzero_words\": {},\n    \"part_b_f101_min_root_list_size\": {},\n    \"part_b_oracle_controls_tested\": {},\n    \"part_b_oracle_controls_recovered\": {},\n    \"part_b_heldout_direct_ops\": {},\n    \"part_b_heldout_direct_relations\": {},\n    \"part_b_heldout_direct_ops_per_rel\": {:.4},\n    \"part_b_heldout_quad_char_ops\": {},\n    \"part_b_heldout_quad_char_relations\": {},\n    \"part_b_heldout_quad_char_over_direct_ratio\": {},\n    \"part_b_heldout_weierstrass_ops\": {},\n    \"part_b_heldout_weierstrass_relations\": {},\n    \"part_b_heldout_weierstrass_over_direct_ratio\": {},\n    \"part_b_heldout_uniform_gs_strict_passes\": {},\n    \"part_b_heldout_uniform_gs_ops\": {},\n    \"part_b_heldout_uniform_gs_relations\": {},\n    \"part_b_aa_ops_ratio\": {:.6}\n  }},\n  \"part_a_rational_s2\": [\n{}\n  ],\n  \"part_a_cells\": [\n{}\n  ],\n  \"part_b_line_subcode_calibrations\": [\n{}\n  ],\n  \"part_b_cells\": [\n{}\n  ]\n}}\n",
        ROOT_SEED,
        wall_s,
        falsifier_fired,
        falsifier_part_a_fired,
        falsifier_part_b_fired,
        a_held_direct_ops,
        a_held_direct_rels,
        a_direct_opr,
        a_held_m1_ops,
        a_held_m1_rels,
        a_m1_ratio,
        a_held_m4_ops,
        a_held_m4_rels,
        a_m4_ratio,
        a_aa_ratio,
        a_ident_t_triples_total,
        a_cusp_s3_violations_total,
        a_held_k64_lifted,
        a_held_k64_valid_t1,
        line_calibrations[0].splitting_nonzero_words,
        line_calibrations[0].nonsplitting_nonzero_words,
        line_calibrations[0].min_full_pass_root_list_size,
        b_oracle_tested_total,
        b_oracle_recovered_total,
        b_held_direct_ops,
        b_held_direct_rels,
        b_direct_opr,
        b_held_b1_ops,
        b_held_b1_rels,
        b_b1_ratio,
        b_held_b2_ops,
        b_held_b2_rels,
        b_b2_ratio,
        b_held_b3_strict_passes,
        b_held_b3_ops,
        b_held_b3_rels,
        b_aa_ratio,
        rat_s2_json.join(",\n"),
        a_cells_json.join(",\n"),
        cal_json.join(",\n"),
        b_cells_json.join(",\n"),
    );

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("write results json");
        println!("wrote {path} in {wall_s:.3}s (falsifier_fired={falsifier_fired})");
    } else {
        print!("{json}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp::{Curve, Point};
    use crate::homotopy::{
        canonicalize_rel3, davidenko_ode_lift_check, newton_lift_fixed_pair, semaev_s3_series,
        verify_signed_rel3, SignedRel3,
    };
    use std::collections::HashSet;

    #[test]
    fn direct_mitm_matches_exhaustive_signed_triple_enumeration() {
        let curve = select_prime_order_curve(101, ROOT_SEED ^ 101, 73, None, None);
        let (fb, targets) = sample_factor_base_and_targets(&curve, 10, 6, ROOT_SEED ^ 0x1234);
        let b = fb.len();
        for rt in targets {
            let ctx = FpCounter::new(curve.p);
            let mitm = direct_mitm_point_join(&curve, &fb, rt, &ctx);
            for &rel in &mitm {
                assert!(verify_signed_rel3(&curve, &fb, rt, rel, &ctx));
            }
            let mut brute: HashSet<SignedRel3> = HashSet::new();
            for i in 0..b {
                for j in i..b {
                    for k in j..b {
                        for &si in &[1i8, -1] {
                            for &sj in &[1i8, -1] {
                                if i == j && si < sj {
                                    continue;
                                }
                                for &sk in &[1i8, -1] {
                                    if j == k && sj < sk {
                                        continue;
                                    }
                                    let cand = canonicalize_rel3([(i, si), (j, sj), (k, sk)]);
                                    if verify_signed_rel3(&curve, &fb, rt, cand, &ctx) {
                                        brute.insert(cand);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let mut brute_vec: Vec<SignedRel3> = brute.into_iter().collect();
            brute_vec.sort_unstable();
            assert_eq!(mitm, brute_vec);
        }
    }

    #[test]
    fn newton_series_exact_and_davidenko_ode_hits_tp_obstruction() {
        let curve = select_prime_order_curve(101, ROOT_SEED ^ 202, 73, None, None);
        let (fb, _) = sample_factor_base_and_targets(&curve, 8, 2, ROOT_SEED ^ 0x9999);
        let ctx = FpCounter::new(101);
        let mut lifted_any = false;
        for i in 0..fb.len() {
            for j in (i + 1)..fb.len() {
                if let Some(branches) =
                    newton_lift_fixed_pair(fb[i].x, fb[j].x, curve.a, curve.b, 102, &ctx)
                {
                    lifted_any = true;
                    let mut x1_s = vec![0u64; 102];
                    let mut x2_s = vec![0u64; 102];
                    x1_s[0] = fb[i].x;
                    x2_s[0] = fb[j].x;
                    for br in &branches {
                        let res = semaev_s3_series(
                            &x1_s, &x2_s, br, curve.a, curve.b, 102, &ctx,
                        );
                        assert!(res.iter().all(|&v| v == 0));
                        let (ode_c, stop) = davidenko_ode_lift_check(
                            fb[i].x, fb[j].x, br[0], curve.a, curve.b, 102, &ctx,
                        );
                        assert_eq!(stop, Some(101));
                        assert_eq!(&ode_c[..], &br[..101]);
                    }
                    break;
                }
            }
            if lifted_any {
                break;
            }
        }
        assert!(lifted_any);
    }

    #[test]
    fn cusp_additive_correspondence_and_rational_s2_positive_control() {
        let ctx = FpCounter::new(1009);
        // u1 + u2 + u3 == 0 mod 1009 => S_3(u1^-2, u2^-2, u3^-2; 0, 0) == 0
        for (u1, u2) in [(3u64, 5u64), (17, 42), (123, 456)] {
            let u3 = ctx.neg(ctx.add(u1, u2));
            let x1 = ctx.sqr(ctx.inv(u1).unwrap());
            let x2 = ctx.sqr(ctx.inv(u2).unwrap());
            let x3 = ctx.sqr(ctx.inv(u3).unwrap());
            assert_eq!(Curve::semaev_s3_with_ab(x1, x2, x3, 0, 0, &ctx), 0);
        }
        for &p in &[101u64, 151, 1009] {
            let m = evaluate_rational_s2_cover(p, ROOT_SEED ^ p, 4);
            assert_eq!(
                m.planted_section_relations_valid_s1,
                m.planted_section_relations_tested
            );
            assert_eq!(m.novel_relations_outside_section_span, 0);
        }
    }

    #[test]
    fn f101_ag_calibration_and_oracle_posterior_positive_control() {
        let cal_curve = select_prime_order_curve(101, ROOT_SEED ^ 999, 89, Some(107), None);
        let cal = run_line_subcode_calibration(&cal_curve);
        assert_eq!(cal.nonzero_words, 100);
        assert_eq!(cal.splitting_nonzero_words, 53);
        assert_eq!(cal.nonsplitting_nonzero_words, 47);
        assert_eq!(cal.min_full_pass_root_list_size, 101);

        for &p in &[101u64, 257, 1009] {
            let summary = run_part_b_cell(p, 12, 4, 4, ROOT_SEED);
            assert_eq!(summary.b4_oracle_controls_tested, 4);
            assert_eq!(summary.b4_oracle_controls_recovered, 4);
            assert_eq!(summary.b3_uniform_gs.strict_score_passes, 0);
        }
        let _ = Point::infinity();
    }
}
