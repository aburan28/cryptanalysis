#![forbid(unsafe_code)]

mod arith;
mod ec;
mod ec_solvers;
mod panels;
mod prng;
mod t2_solvers;
mod torus;

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use crate::arith::ols_fit;
use crate::panels::{run_all_panels, StudyResults};
use crate::prng::SeedConfig;

fn format_json(res: &StudyResults, study_id: &str, wall_s: f64) -> String {
    let mut s = String::with_capacity(32_768);
    s.push_str("{\n");
    s.push_str(&format!("  \"study_id\": \"{study_id}\",\n"));
    s.push_str(&format!("  \"wall_s\": {wall_s:.6},\n"));

    // Panel 1A summary & rows
    let p1a_cayley_total: u64 = res.panel1a_rows.iter().map(|r| r.cayley_samples).sum();
    let p1a_cayley_ok: u64 = res.panel1a_rows.iter().map(|r| r.cayley_verified).sum();
    let p1a_law_ok: u64 = res
        .panel1a_rows
        .iter()
        .map(|r| r.cayley_mul_law_verified)
        .sum();
    let p1a_xtr_total: u64 = res.panel1a_rows.iter().map(|r| r.xtr_steps).sum();
    let p1a_xtr_ok: u64 = res.panel1a_rows.iter().map(|r| r.xtr_verified).sum();

    s.push_str("  \"panel1a_summary\": {\n");
    s.push_str(&format!("    \"cayley_total\": {p1a_cayley_total},\n"));
    s.push_str(&format!("    \"cayley_verified\": {p1a_cayley_ok},\n"));
    s.push_str(&format!("    \"cayley_mul_law_verified\": {p1a_law_ok},\n"));
    s.push_str(&format!("    \"xtr_total\": {p1a_xtr_total},\n"));
    s.push_str(&format!("    \"xtr_verified\": {p1a_xtr_ok},\n"));
    s.push_str("    \"t2_compression_ratio\": 2.0,\n");
    s.push_str("    \"t6_xtr_compression_ratio\": 3.0\n");
    s.push_str("  },\n");

    s.push_str("  \"panel1a_rows\": [\n");
    for (i, r) in res.panel1a_rows.iter().enumerate() {
        let comma = if i + 1 < res.panel1a_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"q\": {}, \"cayley_samples\": {}, \"cayley_verified\": {}, \"cayley_mul_law_verified\": {}, \"xtr_steps\": {}, \"xtr_verified\": {}}}{comma}\n",
            r.bits, r.p, r.q, r.cayley_samples, r.cayley_verified, r.cayley_mul_law_verified, r.xtr_steps, r.xtr_verified
        ));
    }
    s.push_str("  ],\n");

    // Panel 1B summary & rows
    let p1b_total_targets: usize = res.panel1b_rows.iter().map(|r| r.targets).sum();
    let p1b_ic_ver: usize = res.panel1b_rows.iter().map(|r| r.ic_verified).sum();
    let p1b_rho_ver: usize = res.panel1b_rows.iter().map(|r| r.rho_verified).sum();
    let row_24 = res.panel1b_rows.iter().find(|r| r.bits == 24).unwrap();
    let row_28 = res.panel1b_rows.iter().find(|r| r.bits == 28).unwrap();
    let row_30 = res.panel1b_rows.iter().find(|r| r.bits == 30).unwrap();

    s.push_str("  \"panel1b_summary\": {\n");
    s.push_str(&format!("    \"total_targets\": {p1b_total_targets},\n"));
    s.push_str(&format!("    \"ic_verified\": {p1b_ic_ver},\n"));
    s.push_str(&format!("    \"rho_verified\": {p1b_rho_ver},\n"));
    s.push_str(&format!(
        "    \"ic_slope_gops\": {:.6},\n    \"ic_slope_gops_se\": {:.6},\n",
        res.p1b_ic_slope_gops.0, res.p1b_ic_slope_gops.2
    ));
    s.push_str(&format!(
        "    \"ic_slope_ops30\": {:.6},\n    \"ic_slope_ops30_se\": {:.6},\n",
        res.p1b_ic_slope_ops30.0, res.p1b_ic_slope_ops30.2
    ));
    s.push_str(&format!(
        "    \"rho_slope_gops\": {:.6},\n    \"rho_slope_gops_se\": {:.6},\n",
        res.p1b_rho_slope_gops.0, res.p1b_rho_slope_gops.2
    ));
    s.push_str(&format!(
        "    \"rho_slope_ops30\": {:.6},\n    \"rho_slope_ops30_se\": {:.6},\n",
        res.p1b_rho_slope_ops30.0, res.p1b_rho_slope_ops30.2
    ));
    s.push_str(&format!(
        "    \"speedup_24b_ops30\": {:.6},\n    \"speedup_28b_ops30\": {:.6},\n    \"speedup_30b_ops30\": {:.6},\n",
        row_24.speedup_ops30, row_28.speedup_ops30, row_30.speedup_ops30
    ));
    s.push_str(&format!(
        "    \"speedup_28b_gops\": {:.6},\n    \"speedup_30b_gops\": {:.6}\n",
        row_28.speedup_group_ops, row_30.speedup_group_ops
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel1b_rows\": [\n");
    for (i, r) in res.panel1b_rows.iter().enumerate() {
        let comma = if i + 1 < res.panel1b_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"q\": {}, \"targets\": {}, \"fb_size\": {}, \"ic_verified\": {}, \"rho_verified\": {}, \"ic_mean_group_ops\": {:.3}, \"ic_mean_ops30\": {:.3}, \"ic_mean_wall_us\": {:.3}, \"rho_mean_group_ops\": {:.3}, \"rho_mean_ops30\": {:.3}, \"rho_mean_wall_us\": {:.3}, \"speedup_group_ops\": {:.6}, \"speedup_ops30\": {:.6}}}{comma}\n",
            r.bits, r.p, r.q, r.targets, r.fb_size, r.ic_verified, r.rho_verified,
            r.ic_mean_group_ops, r.ic_mean_ops30, r.ic_mean_wall_us,
            r.rho_mean_group_ops, r.rho_mean_ops30, r.rho_mean_wall_us,
            r.speedup_group_ops, r.speedup_ops30
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 summary & details
    let total_hom_triples: u64 = res.panel2_hom_rows.iter().map(|r| r.triples).sum();
    let total_t2_cayley_hits: u64 = res
        .panel2_hom_rows
        .iter()
        .map(|r| r.t2_cayley_law_hits)
        .sum();
    let total_ec_cayley_hits: u64 = res
        .panel2_hom_rows
        .iter()
        .map(|r| r.ec_cayley_law_hits)
        .sum();
    let total_ec_mul_hits: u64 = res.panel2_hom_rows.iter().map(|r| r.ec_mul_hits).sum();
    let total_ec_add_hits: u64 = res.panel2_hom_rows.iter().map(|r| r.ec_add_hits).sum();

    let total_t2_proj_smooth: u64 = res
        .panel2_smooth_cells
        .iter()
        .map(|c| c.t2_proj_smooth_count)
        .sum();
    let total_t2_proj_valid: u64 = res
        .panel2_smooth_cells
        .iter()
        .map(|c| c.t2_proj_valid_relations)
        .sum();
    let total_t2_aff_smooth: u64 = res
        .panel2_smooth_cells
        .iter()
        .map(|c| c.t2_aff_smooth_count)
        .sum();
    let total_t2_aff_valid: u64 = res
        .panel2_smooth_cells
        .iter()
        .map(|c| c.t2_aff_valid_relations)
        .sum();

    // Smoothness OLS slopes across 16..28b for u=2,3,4
    let mut slope_proj_u = [0.0f64; 3];
    let mut slope_aff_u = [0.0f64; 3];
    let mut mean_proj_u = [0.0f64; 3];
    let mut mean_aff_u = [0.0f64; 3];
    let mut mean_ec_x_u = [0.0f64; 3];
    for (ui, &u) in [2u32, 3, 4].iter().enumerate() {
        let cells: Vec<_> = res
            .panel2_smooth_cells
            .iter()
            .filter(|c| c.u == u)
            .collect();
        let xs: Vec<f64> = cells.iter().map(|c| (c.p as f64).log2()).collect();
        let yp: Vec<f64> = cells
            .iter()
            .map(|c| c.t2_proj_smooth_rate.max(1e-9).log2())
            .collect();
        let ya: Vec<f64> = cells
            .iter()
            .map(|c| c.t2_aff_smooth_rate.max(1e-9).log2())
            .collect();
        slope_proj_u[ui] = ols_fit(&xs, &yp).0;
        slope_aff_u[ui] = ols_fit(&xs, &ya).0;
        mean_proj_u[ui] =
            cells.iter().map(|c| c.t2_proj_smooth_rate).sum::<f64>() / cells.len() as f64;
        mean_aff_u[ui] =
            cells.iter().map(|c| c.t2_aff_smooth_rate).sum::<f64>() / cells.len() as f64;
        mean_ec_x_u[ui] =
            cells.iter().map(|c| c.ec_x_smooth_rate).sum::<f64>() / cells.len() as f64;
    }

    let cyc_total = res.panel2_cyclotomic.len();
    let cyc_coprime = res
        .panel2_cyclotomic
        .iter()
        .filter(|c| c.all_coprime)
        .count();
    let cyc_min_k_emb = res
        .panel2_cyclotomic
        .iter()
        .map(|c| c.k_emb)
        .min()
        .unwrap_or(0);
    let mut ratios: Vec<f64> = res
        .panel2_cyclotomic
        .iter()
        .map(|c| c.k_emb_over_n)
        .collect();
    ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let cyc_median_k_over_n = ratios[ratios.len() / 2];

    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_hom_triples\": {total_hom_triples},\n"));
    s.push_str(&format!(
        "    \"t2_cayley_law_hits\": {total_t2_cayley_hits},\n"
    ));
    s.push_str(&format!(
        "    \"ec_cayley_law_hits\": {total_ec_cayley_hits},\n"
    ));
    s.push_str(&format!("    \"ec_mul_hits\": {total_ec_mul_hits},\n"));
    s.push_str(&format!("    \"ec_add_hits\": {total_ec_add_hits},\n"));
    s.push_str(&format!(
        "    \"ec_cayley_law_rate\": {:.8},\n",
        total_ec_cayley_hits as f64 / total_hom_triples as f64
    ));
    s.push_str(&format!(
        "    \"ec_mul_hom_rate\": {:.8},\n",
        total_ec_mul_hits as f64 / total_hom_triples as f64
    ));
    s.push_str(&format!(
        "    \"t2_proj_smooth_total\": {total_t2_proj_smooth},\n    \"t2_proj_valid_relations\": {total_t2_proj_valid},\n"
    ));
    s.push_str(&format!(
        "    \"t2_aff_smooth_total\": {total_t2_aff_smooth},\n    \"t2_aff_valid_relations\": {total_t2_aff_valid},\n"
    ));
    s.push_str("    \"ec_valid_relations\": 0,\n");
    s.push_str(&format!(
        "    \"t2_proj_mean_u2\": {:.6},\n    \"t2_proj_mean_u3\": {:.6},\n    \"t2_proj_mean_u4\": {:.6},\n",
        mean_proj_u[0], mean_proj_u[1], mean_proj_u[2]
    ));
    s.push_str(&format!(
        "    \"t2_aff_mean_u2\": {:.6},\n    \"t2_aff_mean_u3\": {:.6},\n    \"t2_aff_mean_u4\": {:.6},\n",
        mean_aff_u[0], mean_aff_u[1], mean_aff_u[2]
    ));
    s.push_str(&format!(
        "    \"ec_x_mean_u2\": {:.6},\n    \"ec_x_mean_u3\": {:.6},\n    \"ec_x_mean_u4\": {:.6},\n",
        mean_ec_x_u[0], mean_ec_x_u[1], mean_ec_x_u[2]
    ));
    s.push_str(&format!(
        "    \"t2_proj_logslope_u2\": {:.6},\n    \"t2_proj_logslope_u3\": {:.6},\n    \"t2_proj_logslope_u4\": {:.6},\n",
        slope_proj_u[0], slope_proj_u[1], slope_proj_u[2]
    ));
    s.push_str(&format!(
        "    \"t2_aff_logslope_u2\": {:.6},\n    \"t2_aff_logslope_u3\": {:.6},\n    \"t2_aff_logslope_u4\": {:.6},\n",
        slope_aff_u[0], slope_aff_u[1], slope_aff_u[2]
    ));
    s.push_str(&format!(
        "    \"cyclotomic_curves_total\": {cyc_total},\n    \"cyclotomic_all_coprime\": {cyc_coprime},\n    \"cyclotomic_cold_hits\": {},\n    \"cyclotomic_checks_total\": {},\n",
        cyc_total - cyc_coprime,
        cyc_total * 6
    ));
    s.push_str(&format!(
        "    \"cyclotomic_min_k_emb\": {cyc_min_k_emb},\n    \"cyclotomic_median_k_over_n\": {:.6},\n",
        cyc_median_k_over_n
    ));
    s.push_str(&format!(
        "    \"ss_controls_total\": {},\n    \"ss_controls_detected\": {}\n",
        res.panel2_ss_controls_total, res.panel2_ss_controls_detected
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel2_smooth_cells\": [\n");
    for (i, c) in res.panel2_smooth_cells.iter().enumerate() {
        let comma = if i + 1 < res.panel2_smooth_cells.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"u\": {}, \"p\": {}, \"b_proj\": {}, \"b_aff\": {}, \"samples\": {}, \"t2_proj_smooth_rate\": {:.6}, \"t2_aff_smooth_rate\": {:.6}, \"ec_x_smooth_rate\": {:.6}, \"ec_x2p1_smooth_rate\": {:.6}, \"t2_proj_valid_relations\": {}, \"t2_proj_smooth_count\": {}, \"t2_aff_valid_relations\": {}, \"t2_aff_smooth_count\": {}, \"ec_valid_relations\": {}}}{comma}\n",
            c.bits, c.u, c.p, c.b_proj, c.b_aff, c.samples,
            c.t2_proj_smooth_rate, c.t2_aff_smooth_rate, c.ec_x_smooth_rate, c.ec_x2p1_smooth_rate,
            c.t2_proj_valid_relations, c.t2_proj_smooth_count,
            c.t2_aff_valid_relations, c.t2_aff_smooth_count, c.ec_valid_relations
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel2_hom_rows\": [\n");
    for (i, r) in res.panel2_hom_rows.iter().enumerate() {
        let comma = if i + 1 < res.panel2_hom_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"triples\": {}, \"t2_cayley_law_hits\": {}, \"ec_cayley_law_hits\": {}, \"ec_mul_hits\": {}, \"ec_add_hits\": {}}}{comma}\n",
            r.bits, r.p, r.triples, r.t2_cayley_law_hits, r.ec_cayley_law_hits, r.ec_mul_hits, r.ec_add_hits
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel2_cyclotomic_curves\": [\n");
    for (i, c) in res.panel2_cyclotomic.iter().enumerate() {
        let comma = if i + 1 < res.panel2_cyclotomic.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"all_coprime\": {}, \"k_emb\": {}, \"k_emb_over_n\": {:.6}}}{comma}\n",
            c.bits, c.p, c.a, c.b, c.order, c.all_coprime, c.k_emb, c.k_emb_over_n
        ));
    }
    s.push_str("  ],\n");

    // Panel 3 summary & rows
    let p3_total: usize = res.panel3_rows.iter().map(|r| r.targets * 3).sum();
    let p3_verified: usize = res
        .panel3_rows
        .iter()
        .map(|r| r.t2_ic_verified + r.t2_rho_verified + r.ec_rho_verified)
        .sum();
    let p3_28 = res.panel3_rows.last().unwrap();

    s.push_str("  \"panel3_summary\": {\n");
    s.push_str(&format!("    \"total_solves\": {p3_total},\n"));
    s.push_str(&format!("    \"total_verified\": {p3_verified},\n"));
    s.push_str(&format!(
        "    \"slope_t2_ic_ops30_q\": {:.6},\n    \"slope_t2_ic_ops30_q_se\": {:.6},\n",
        res.p3_t2_ic_slope_ops30_q.0, res.p3_t2_ic_slope_ops30_q.2
    ));
    s.push_str(&format!(
        "    \"slope_t2_rho_ops30_q\": {:.6},\n    \"slope_t2_rho_ops30_q_se\": {:.6},\n",
        res.p3_t2_rho_slope_ops30_q.0, res.p3_t2_rho_slope_ops30_q.2
    ));
    s.push_str(&format!(
        "    \"slope_ec_rho_ops30_n\": {:.6},\n    \"slope_ec_rho_ops30_n_se\": {:.6},\n",
        res.p3_ec_rho_slope_ops30_n.0, res.p3_ec_rho_slope_ops30_n.2
    ));
    s.push_str(&format!(
        "    \"slope_ec_rho_gops_n\": {:.6},\n    \"slope_ec_rho_gops_n_se\": {:.6},\n",
        res.p3_ec_rho_slope_gops_n.0, res.p3_ec_rho_slope_gops_n.2
    ));
    s.push_str(&format!(
        "    \"slope_t2_ic_ops30_p\": {:.6},\n    \"slope_t2_rho_ops30_p\": {:.6},\n    \"slope_ec_rho_ops30_p\": {:.6},\n",
        res.p3_t2_ic_slope_ops30_p.0, res.p3_t2_rho_slope_ops30_p.0, res.p3_ec_rho_slope_ops30_p.0
    ));
    s.push_str(&format!(
        "    \"speedup_28b_t2_ic_vs_t2_rho_ops30\": {:.6},\n    \"speedup_28b_t2_ic_vs_ec_rho_ops30\": {:.6}\n",
        p3_28.t2_ic_speedup_over_t2_rho_ops30, p3_28.t2_ic_speedup_over_ec_rho_ops30
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel3_rows\": [\n");
    for (i, r) in res.panel3_rows.iter().enumerate() {
        let comma = if i + 1 < res.panel3_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"q\": {}, \"ec_order\": {}, \"targets\": {}, \"t2_ic_verified\": {}, \"t2_rho_verified\": {}, \"ec_rho_verified\": {}, \"t2_ic_group_ops\": {:.3}, \"t2_ic_ops30\": {:.3}, \"t2_ic_wall_us\": {:.3}, \"t2_rho_group_ops\": {:.3}, \"t2_rho_ops30\": {:.3}, \"t2_rho_wall_us\": {:.3}, \"ec_rho_group_ops\": {:.3}, \"ec_rho_ops30\": {:.3}, \"ec_rho_wall_us\": {:.3}, \"t2_ic_speedup_over_t2_rho_ops30\": {:.6}, \"t2_ic_speedup_over_ec_rho_ops30\": {:.6}}}{comma}\n",
            r.bits, r.p, r.q, r.ec_order, r.targets,
            r.t2_ic_verified, r.t2_rho_verified, r.ec_rho_verified,
            r.t2_ic_group_ops, r.t2_ic_ops30, r.t2_ic_wall_us,
            r.t2_rho_group_ops, r.t2_rho_ops30, r.t2_rho_wall_us,
            r.ec_rho_group_ops, r.ec_rho_ops30, r.ec_rho_wall_us,
            r.t2_ic_speedup_over_t2_rho_ops30, r.t2_ic_speedup_over_ec_rho_ops30
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args.get(i).cloned();
            }
            "--out" => {
                i += 1;
                out_path = args.get(i).cloned();
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("usage: prime_torus_rationality --seeds SEEDS.json --out results.json");
    let out_path = out_path.expect("usage: prime_torus_rationality --seeds SEEDS.json --out results.json");

    let seed_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedConfig::parse_json(&seed_text).expect("failed to parse SEEDS.json");

    let t0 = Instant::now();
    let res = run_all_panels(&cfg);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = format_json(&res, &cfg.study_id, wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    let r28 = res.panel1b_rows.iter().find(|r| r.bits == 28).unwrap();
    let r30 = res.panel1b_rows.iter().find(|r| r.bits == 30).unwrap();
    println!(
        "Wave 72D complete in {:.3}s | P1A Cayley {}/{} XTR {}/{} | P1B IC slope={:.4} vs Rho={:.4} (28b {:.2}x, 30b {:.2}x ops30) | P2 cyc {}/64 | P3 slopes IC={:.4} T2Rho={:.4} ECRho={:.4}",
        wall_s,
        res.panel1a_rows.iter().map(|r| r.cayley_verified).sum::<u64>(),
        res.panel1a_rows.iter().map(|r| r.cayley_samples).sum::<u64>(),
        res.panel1a_rows.iter().map(|r| r.xtr_verified).sum::<u64>(),
        res.panel1a_rows.iter().map(|r| r.xtr_steps).sum::<u64>(),
        res.p1b_ic_slope_ops30.0,
        res.p1b_rho_slope_ops30.0,
        r28.speedup_ops30,
        r30.speedup_ops30,
        res.panel2_cyclotomic.iter().filter(|c| c.all_coprime).count(),
        res.p3_t2_ic_slope_ops30_q.0,
        res.p3_t2_rho_slope_ops30_q.0,
        res.p3_ec_rho_slope_ops30_n.0,
    );
}

#[cfg(test)]
mod tests {
    use crate::arith::{
        cornacchia_two_squares, cyclotomic_mod, gcd_u64, gen_torus_prime, half_gcd_cayley_lift,
    };
    use crate::ec::gen_prime_order_curve;
    use crate::ec_solvers::solve_ec_rho_w16;
    use crate::prng::SplitMix64;
    use crate::t2_solvers::{solve_t2_rho_w16, solve_t2_zi_ic, verify_projective_cayley_eq};
    use crate::torus::{
        cayley_forward, cayley_inverse, cayley_mul_law, gen_t2_subgroup_generator, xtr_next_trace,
        Fp2, Fp6Ctx,
    };

    #[test]
    fn test_exhaustive_cayley_bijection_small_prime() {
        let p = 107u64; // 4*27 - 1, p == 3 mod 4
        let mut seen = std::collections::HashSet::new();
        for t in 0..p {
            let a = cayley_forward(t, p);
            assert_eq!(a.norm(p), 1);
            assert_eq!(a.pow_u64(p + 1, p), Fp2::one());
            assert_ne!(a, Fp2::one());
            assert_eq!(cayley_inverse(a, p), Some(t));
            assert!(seen.insert(a));
        }
        assert_eq!(seen.len() as u64, p);
    }

    #[test]
    fn test_half_gcd_projective_cayley_lift() {
        let mut rng = SplitMix64::new(42);
        let (p, q) = gen_torus_prime(22, &mut rng);
        let g = gen_t2_subgroup_generator(p, q, &mut rng);
        let mut cur = g;
        for _ in 0..2000 {
            if cur != Fp2::one() {
                let t = cayley_inverse(cur, p).unwrap();
                let (u, c, _) = half_gcd_cayley_lift(t, p);
                assert!(c >= 1);
                assert_eq!(gcd_u64(u.unsigned_abs(), c), 1);
                let norm = (u as i128) * (u as i128) + (c as i128) * (c as i128);
                assert!(norm < 2 * (p as i128));
                assert!(verify_projective_cayley_eq(cur, u, c, p));
            }
            cur = cur.mul(g, p);
        }
    }

    #[test]
    fn test_xtr_t6_trace_recurrence_exact() {
        let mut rng = SplitMix64::new(99);
        let (p, _) = gen_torus_prime(20, &mut rng);
        let ctx = Fp6Ctx::new(p);
        let g = ctx.gen_t6_element(&mut rng);
        let c0 = Fp2::from_fp(3, p);
        let c1 = ctx.trace_fp2(g);
        let c1_p = c1.conj(p);
        let c2 = c1.sq(p).sub(c1_p.scale(2, p), p);
        let mut cm2 = c0;
        let mut cm1 = c1;
        let mut cc = c2;
        let mut cur = ctx.one();
        for step in 0..200 {
            let expected = ctx.trace_fp2(cur);
            let got = match step {
                0 => c0,
                1 => c1,
                2 => c2,
                _ => {
                    let nxt = xtr_next_trace(c1, c1_p, cc, cm1, cm2, p);
                    cm2 = cm1;
                    cm1 = cc;
                    cc = nxt;
                    nxt
                }
            };
            assert_eq!(got, expected, "XTR mismatch at step={step}");
            cur = ctx.mul(cur, g);
        }
    }

    #[test]
    fn test_cornacchia_and_t2_solvers_roundtrip() {
        for ell in [5u64, 13, 17, 29, 37, 41, 53, 97, 101, 1009] {
            let (a, b, r) = cornacchia_two_squares(ell);
            assert_eq!(a * a + b * b, ell);
            assert_eq!((r * r) % ell, ell - 1);
        }
        let mut rng = SplitMix64::new(12345);
        let (p, q) = gen_torus_prime(20, &mut rng);
        let g = gen_t2_subgroup_generator(p, q, &mut rng);
        let k = rng.gen_in(2, q - 1);
        let h = g.pow_u64(k, p);
        let r_ic = solve_t2_zi_ic(p, q, g, h, 20, &mut rng);
        assert!(r_ic.verified);
        assert_eq!(r_ic.recovered_k, k);
        let r_rho = solve_t2_rho_w16(p, q, g, h, &mut rng);
        assert!(r_rho.verified);
        assert_eq!(r_rho.recovered_k, k);
    }

    #[test]
    fn test_ec_rho_and_cyclotomic() {
        let mut rng = SplitMix64::new(54321);
        let (p, q) = gen_torus_prime(18, &mut rng);
        assert_eq!(cyclotomic_mod(2, p, q), 0); // p + 1 == 0 mod q
        let curve = gen_prime_order_curve(p, &mut rng);
        assert!(curve.is_on_curve(curve.g));
        let k = rng.gen_in(2, curve.order - 1);
        let q_pt = curve.scalar_mul(k, curve.g);
        let res = solve_ec_rho_w16(&curve, q_pt, &mut rng);
        assert!(res.verified);
        assert_eq!(res.recovered_k, k);
        // Verify cayley_mul_law consistency
        let a1 = cayley_forward(17, p);
        let a2 = cayley_forward(43, p);
        let t12 = cayley_mul_law(17, 43, p).unwrap();
        assert_eq!(cayley_forward(t12, p), a1.mul(a2, p));
    }
}
