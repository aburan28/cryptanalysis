#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_neron_tate_lift::{
    run_panel1, run_panel2, run_panel3, serialize_results_json, SeedsConfig,
};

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
    let seeds_path = seeds_path.expect("missing --seeds <path>");
    let out_path = out_path.expect("missing --out <path>");

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = SeedsConfig::parse_json(&seeds_text);

    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg);
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let json = serialize_results_json(&p1, &p2, &p3, wall_ms);
    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    eprintln!(
        "Wave 72A done in {:.3} s | P1: torsion {}/{} ({}/{} LN), Cremona {}/{} rec (min R^2={:.5}, max {}b) | P2: naive {}/{} mod-p (min R^2={:.5}, 24b k=8 {:.0}b), Xedni {}/{} mem, {}/{} mod-p (min R^2={:.5}, LLL {:.2}x, 24b k=6 {:.0}b) | P3: pos-ctrl {}/{}, cold Xedni {}/{} rels ({} tests), rho {}/{} (alpha={:.4})",
        wall_ms / 1000.0,
        p1.torsion_curves_ok,
        p1.torsion_rows.len(),
        p1.torsion_lutz_nagell_ok,
        p1.torsion_points_total,
        p1.cremona_recovered_total,
        p1.cremona_targets_total,
        p1.min_cremona_r2,
        p1.max_cremona_tate_bits,
        p2.naive_mod_p_verified,
        p2.naive_mod_p_total,
        p2.naive_min_r2,
        p2.naive_24b_mean_k8_bits,
        p2.xedni_membership_verified,
        p2.xedni_membership_total,
        p2.xedni_mod_p_verified,
        p2.xedni_mod_p_total,
        p2.xedni_min_r2,
        p2.xedni_mean_lll_compression,
        p2.xedni_24b_mean_k6_bits,
        p3.pos_ctrl_verified,
        p3.pos_ctrl_total,
        p3.cold_xedni_exact_relations_found,
        p3.cold_xedni_total,
        p3.cold_xedni_candidates_total,
        p3.rho_verified_solves,
        p3.rho_total_solves,
        p3.rho_ops30_ols.slope,
    );
}
