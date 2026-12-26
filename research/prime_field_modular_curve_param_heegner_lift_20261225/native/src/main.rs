#![forbid(unsafe_code)]

use prime_modular_heegner_lift::{run_full_study, SeedsConfig};
use std::env;
use std::fs;
use std::path::PathBuf;

fn extract_u64(json: &str, key: &str, default: u64) -> u64 {
    let needle = format!("\"{key}\"");
    if let Some(pos) = json.find(&needle) {
        let rest = &json[pos + needle.len()..];
        if let Some(colon) = rest.find(':') {
            let after = rest[colon + 1..].trim_start();
            let num_str: String = after
                .chars()
                .take_while(|c| c.is_ascii_digit())
                .collect();
            if let Ok(v) = num_str.parse::<u64>() {
                return v;
            }
        }
    }
    default
}

fn extract_u64_in_section(json: &str, section: &str, key: &str, default: u64) -> u64 {
    let sec_needle = format!("\"{section}\"");
    if let Some(pos) = json.find(&sec_needle) {
        return extract_u64(&json[pos..], key, default);
    }
    default
}

fn load_seeds(path: &PathBuf) -> SeedsConfig {
    let mut cfg = SeedsConfig::default();
    if let Ok(text) = fs::read_to_string(path) {
        cfg.master_seed = extract_u64(&text, "master_seed", cfg.master_seed);
        cfg.max_prime_q = extract_u64(&text, "max_prime_q", cfg.max_prime_q as u64) as usize;
        cfg.q_expansion_terms =
            extract_u64(&text, "q_expansion_terms", cfg.q_expansion_terms as u64) as usize;
        cfg.eta_crosscheck_terms =
            extract_u64(&text, "eta_crosscheck_terms", cfg.eta_crosscheck_terms as u64) as usize;
        cfg.planted_seed = extract_u64(&text, "planted_seed", cfg.planted_seed);
        cfg.panel2_seed =
            extract_u64_in_section(&text, "panel2_x0_velu", "seed", cfg.panel2_seed);
        cfg.panel3_seed =
            extract_u64_in_section(&text, "panel3_serre_galois", "seed", cfg.panel3_seed);
        cfg.cold_cohort_seed = extract_u64(&text, "cold_cohort_seed", cfg.cold_cohort_seed);
        cfg.rho_seed = extract_u64(&text, "rho_seed", cfg.rho_seed);
        cfg.rho_aa_seed = extract_u64(&text, "rho_aa_seed", cfg.rho_aa_seed);
        cfg.x0_ic_seed = extract_u64(&text, "x0_ic_seed", cfg.x0_ic_seed);
    }
    cfg
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            _ => {
                i += 1;
            }
        }
    }
    let cfg = seeds_path.as_ref().map(load_seeds).unwrap_or_default();
    let json = run_full_study(&cfg);
    if let Some(out) = out_path {
        if let Some(parent) = out.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent).expect("create output parent dir");
            }
        }
        fs::write(&out, &json).expect("write results json");
        eprintln!("Wrote {} bytes to {}", json.len(), out.display());
    } else {
        println!("{json}");
    }
}
