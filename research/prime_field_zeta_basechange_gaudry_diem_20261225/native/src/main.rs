#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;

use prime_zeta_basechange_gd::panels::{parse_seeds_json, run_all_panels};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    let seeds_path = seeds_path.expect("missing --seeds <path>");
    let out_path = out_path.expect("missing --out <path>");

    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");
    let cfg = parse_seeds_json(&seeds_text);
    let (json, banner) = run_all_panels(&cfg);

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results.json");

    println!(
        "Wave 81D completed in {:.3}s | P1A fp2={}/{}, fp3={}/{} | P1B div={}/{}, gcd>1={}/{}, ext={}/{} | P2 GD={}/{} (slope={:.4} vs rho={:.4}) | P3 collapse={:.4}, pen2={:.2}x, pen3={:.2}x, rho1={:.4}, s3={:.4}",
        banner.elapsed_s,
        banner.p1a_fp2_exact,
        banner.p1a_total,
        banner.p1a_fp3_exact,
        banner.p1a_total,
        banner.p1b_div_exact,
        banner.p1b_div_total,
        banner.p1b_gcd_hits,
        banner.p1b_gcd_total,
        banner.p1b_ext_checks_ok,
        banner.p1b_ext_checks_total,
        banner.p2_gd_verified,
        banner.p2_curves,
        banner.p2_gd_slope,
        banner.p2_rho_slope,
        banner.p3_collapse_rate,
        banner.p3_pen2,
        banner.p3_pen3,
        banner.p3_rho1_slope,
        banner.p3_s3_slope,
    );
}
