#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_bilinear_tensor_rank::panels::{
    run_panel1, run_panel2, run_panel3, run_panel4, serialize_results_json, SeedConfig,
};

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            _ => {
                i += 1;
            }
        }
    }
    if seeds_path.is_empty() || out_path.is_empty() {
        eprintln!("Usage: prime_bilinear_tensor_rank --seeds SEEDS.json --out results.json");
        std::process::exit(2);
    }

    let t_start = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let cfg = SeedConfig::from_json(&seeds_text);

    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg);
    let p4 = run_panel4(&cfg, &p3.curves);

    let total_wall_s = t_start.elapsed().as_secs_f64();
    let json = serialize_results_json(&cfg, &p1, &p2, &p3, &p4, total_wall_s);
    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create output parent dir");
        }
    }
    fs::write(&out_path, json).expect("write results.json");

    println!(
        "Wave 82C complete in {:.3}s | P1 Strassen2x2={}/{} | P2 TateBilin={}/{} TateSlope={:.4} vs RhoSlope={:.4} | P3 Mode333={} | P4 Verified={}/{} MontRho={:.4} StrassenS3={:.4} OracleS3={:.4}",
        total_wall_s,
        p1.strassen2x2_pairs_ok,
        p1.strassen2x2_pairs_total,
        p2.tate_bilin_ok_total,
        p2.tate_bilin_total,
        p2.ols_tate_ic.slope,
        p2.ols_ss_rho.slope,
        p3.all_mode_ranks_333,
        p4.total_verified,
        p4.total_solves,
        p4.ols_mont_rho_fmul.slope,
        p4.ols_strassen_s3_fmul.slope,
        p4.ols_oracle_s3_fmul.slope,
    );
}
