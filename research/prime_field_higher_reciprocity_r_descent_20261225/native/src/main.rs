#![forbid(unsafe_code)]

use prime_higher_reciprocity_r_descent::{
    render_results_json, run_panel1, run_panel2, run_panel3, run_panel4, SeedsConfig,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(args[i].clone());
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    let cfg = if let Some(sp) = seeds_path {
        let raw = fs::read_to_string(&sp).expect("failed to read seeds json");
        SeedsConfig::from_json_str(&raw)
    } else {
        SeedsConfig::default()
    };

    let t0 = Instant::now();
    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg);
    let p4 = run_panel4(&cfg, &p1, &p2, &p3);
    let total_wall_s = t0.elapsed().as_secs_f64();

    let json = render_results_json(&p1, &p2, &p3, &p4, total_wall_s);
    if let Some(op) = out_path {
        let p = Path::new(&op);
        if let Some(parent) = p.parent() {
            fs::create_dir_all(parent).expect("create output dir");
        }
        fs::write(p, &json).expect("write results.json");
    }

    eprintln!(
        "Wave 93D complete in {:.3}s | P1 CRT420 {}/{} Gauss {}/{} Eisen {}/{} | P2 2-desc {}/{} 3-desc {}/{} 5-desc {}/{} | P3 torsion {}/{} div {}/{} leaked {}/{} max|Z|={:.3} | P4 rho {}/{} S={:.3} OLS={:.3}",
        total_wall_s,
        p1.exact_crt420,
        p1.total_targets,
        p1.gauss_pairs_pass,
        p1.gauss_pairs_total,
        p1.eisenstein_pairs_pass,
        p1.eisenstein_pairs_total,
        p2.descent_2.exact_recovered,
        p2.descent_2.targets,
        p2.descent_3.exact_recovered,
        p2.descent_3.targets,
        p2.descent_5.exact_recovered,
        p2.descent_5.targets,
        p3.rational_r_torsion_pairs_found,
        p3.total_curve_r_pairs,
        p3.r_divisibility_targets_pass,
        p3.total_targets,
        p3.curves_leaking_any,
        p3.total_curves,
        p3.max_abs_z_overall,
        p4.rho_verified,
        p4.rho_total_targets,
        p4.rho_mean_s,
        p4.rho_ols_log2_ops_vs_bits,
    );
}
