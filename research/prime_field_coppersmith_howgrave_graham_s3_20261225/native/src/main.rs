#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_coppersmith_s3_wall::panels::{
    OlsFit, SeedsConfig, run_panel1, run_panel2, run_panel3, run_panel4,
};

fn extract_u64_key(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64 failed")
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() { None } else { Some(t.parse::<u32>().expect("u32")) }
        })
        .collect()
}

fn load_seeds(path: &Path) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("read SEEDS.json");
    SeedsConfig {
        panel1_semiprime_gen: extract_u64_key(&text, "panel1_semiprime_gen"),
        panel1_rsa_e3_instances: extract_u64_key(&text, "panel1_rsa_e3_instances"),
        panel1_partial_p_instances: extract_u64_key(&text, "panel1_partial_p_instances"),
        panel2_planted_curve_gen: extract_u64_key(&text, "panel2_planted_curve_gen"),
        panel2_planted_pairs: extract_u64_key(&text, "panel2_planted_pairs"),
        panel3_cold_curve_gen: extract_u64_key(&text, "panel3_cold_curve_gen"),
        panel3_cold_targets: extract_u64_key(&text, "panel3_cold_targets"),
        panel4_rho_targets: extract_u64_key(&text, "panel4_rho_targets"),
        panel4_rho_walks: extract_u64_key(&text, "panel4_rho_walks"),
        panel4_ic_shifts: extract_u64_key(&text, "panel4_ic_shifts"),
        panel1_bits: extract_u32_array(&text, "panel1_semiprime_bits"),
        panel2_bits: extract_u32_array(&text, "panel2_planted_curve_bits"),
        panel3_bits: extract_u32_array(&text, "panel3_cold_curve_bits"),
        cold_targets_per_curve: extract_u64_key(&text, "cold_targets_per_curve") as usize,
        rho_targets_per_curve: extract_u64_key(&text, "rho_targets_per_curve") as usize,
    }
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.ci95_low, o.ci95_high
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::from("SEEDS.json");
    let mut out_path = String::from("out/results.json");
    let mut i = 1usize;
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
            _ => {}
        }
        i += 1;
    }

    let t_total = Instant::now();
    let cfg = load_seeds(Path::new(&seeds_path));

    let p1 = run_panel1(&cfg);
    let p2 = run_panel2(&cfg);
    let p3 = run_panel3(&cfg, &p2.curves);
    let p4 = run_panel4(&cfg, &p3.cold_curves);
    let total_wall_s = t_total.elapsed().as_secs_f64();

    // Summary aggregates
    let a1_ver = p1.a1_rows.iter().filter(|r| r.verified).count();
    let a1_hg = p1.a1_rows.iter().filter(|r| r.hg_certified).count();
    let a1_z = p1.a1_rows.iter().filter(|r| r.h_vanishes_over_z).count();
    let a1_max_hg = p1.a1_rows.iter().map(|r| r.hg_ratio).fold(0.0f64, f64::max);
    let a1_48b_speedup_sqrt: f64 = {
        let r48: Vec<f64> = p1
            .a1_rows
            .iter()
            .filter(|r| r.bits == 48)
            .map(|r| (r.naive_sqrt_ops as f64) / (r.lll.vec_ops.max(1) as f64))
            .collect();
        r48.iter().sum::<f64>() / (r48.len().max(1) as f64)
    };
    let a1_24b_speedup_sqrt: f64 = {
        let r24: Vec<f64> = p1
            .a1_rows
            .iter()
            .filter(|r| r.bits == 24)
            .map(|r| (r.naive_sqrt_ops as f64) / (r.lll.vec_ops.max(1) as f64))
            .collect();
        r24.iter().sum::<f64>() / (r24.len().max(1) as f64)
    };

    let a2_ver = p1.a2_rows.iter().filter(|r| r.verified).count();
    let a2_hg = p1.a2_rows.iter().filter(|r| r.hg_certified).count();
    let a2_z = p1.a2_rows.iter().filter(|r| r.h_vanishes_over_z).count();
    let a2_max_hg = p1.a2_rows.iter().map(|r| r.hg_ratio).fold(0.0f64, f64::max);

    let p2_ver = p2.rows.iter().filter(|r| r.res.verified_ec).count();
    let p2_hg1 = p2.rows.iter().filter(|r| r.res.hg_cert_1).count();
    let p2_hg2 = p2.rows.iter().filter(|r| r.res.hg_cert_2).count();
    let p2_z1 = p2.rows.iter().filter(|r| r.res.h1_vanishes_planted).count();
    let p2_z2 = p2.rows.iter().filter(|r| r.res.h2_vanishes_planted).count();
    let p2_max_hg1 = p2.rows.iter().map(|r| r.res.r_hg_1).fold(0.0f64, f64::max);

    let max_rho_bytes = p4.rows.iter().map(|r| r.rho_peak_bytes).max().unwrap_or(0);
    let b18_rho_ops: f64 = {
        let v: Vec<f64> = p4.rows.iter().filter(|r| r.bits == 18).map(|r| r.rho_mean_ops30).collect();
        v.iter().sum::<f64>() / (v.len().max(1) as f64)
    };
    let b18_ic_ops: f64 = {
        let v: Vec<f64> = p4.rows.iter().filter(|r| r.bits == 18).map(|r| r.ic_ops30 as f64).collect();
        v.iter().sum::<f64>() / (v.len().max(1) as f64)
    };
    let b18_ic_over_rho = b18_ic_ops / b18_rho_ops.max(1.0);

    // Serialize JSON cleanly with zero external crates
    let mut j = String::with_capacity(65_536);
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-BIVAR-S3-WALL-20261225\",\n");
    j.push_str(&format!("  \"total_wall_s\": {:.4},\n", total_wall_s));

    // Panel 1 summary + rows
    j.push_str("  \"panel1_summary\": {\n");
    j.push_str(&format!("    \"total_semiprimes\": {},\n", p1.a1_rows.len()));
    j.push_str(&format!("    \"a1_verified\": {},\n", a1_ver));
    j.push_str(&format!("    \"a1_hg_certified\": {},\n", a1_hg));
    j.push_str(&format!("    \"a1_h_vanishes_z\": {},\n", a1_z));
    j.push_str(&format!("    \"a1_max_hg_ratio\": {:.6},\n", a1_max_hg));
    j.push_str(&format!("    \"a1_24b_mean_speedup_vs_sqrt\": {:.2},\n", a1_24b_speedup_sqrt));
    j.push_str(&format!("    \"a1_48b_mean_speedup_vs_sqrt\": {:.2},\n", a1_48b_speedup_sqrt));
    j.push_str(&format!("    \"a1_ols_vec_ops\": {},\n", fmt_ols(&p1.a1_ols_vec_ops)));
    j.push_str(&format!("    \"a1_ols_wall_us\": {},\n", fmt_ols(&p1.a1_ols_wall_us)));
    j.push_str(&format!("    \"a2_verified\": {},\n", a2_ver));
    j.push_str(&format!("    \"a2_hg_certified\": {},\n", a2_hg));
    j.push_str(&format!("    \"a2_h_vanishes_z\": {},\n", a2_z));
    j.push_str(&format!("    \"a2_max_hg_ratio\": {:.6},\n", a2_max_hg));
    j.push_str(&format!("    \"a2_ols_vec_ops\": {},\n", fmt_ols(&p1.a2_ols_vec_ops)));
    j.push_str(&format!("    \"a2_ols_wall_us\": {}\n", fmt_ols(&p1.a2_ols_wall_us)));
    j.push_str("  },\n");

    j.push_str("  \"panel1_a1_rows\": [\n");
    for (idx, r) in p1.a1_rows.iter().enumerate() {
        let comma = if idx + 1 == p1.a1_rows.len() { "" } else { "," };
        j.push_str(&format!(
            "    {{\"bits\":{},\"M\":{},\"X\":{},\"x0\":{},\"verified\":{},\"hg_ratio\":{:.6},\"hg_cert\":{},\"swaps\":{},\"vec_ops\":{},\"wall_us\":{:.2},\"naive_box\":{},\"naive_sqrt\":{}}}{}\n",
            r.bits, r.modulus, r.x_bound, r.x0_true, r.verified, r.hg_ratio, r.hg_certified,
            r.lll.swaps, r.lll.vec_ops, r.wall_us, r.naive_box_ops, r.naive_sqrt_ops, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel1_a2_rows\": [\n");
    for (idx, r) in p1.a2_rows.iter().enumerate() {
        let comma = if idx + 1 == p1.a2_rows.len() { "" } else { "," };
        j.push_str(&format!(
            "    {{\"bits\":{},\"M\":{},\"p\":{},\"X\":{},\"x0\":{},\"verified\":{},\"hg_ratio\":{:.6},\"hg_cert\":{},\"swaps\":{},\"vec_ops\":{},\"wall_us\":{:.2},\"naive_box\":{},\"naive_sqrt\":{}}}{}\n",
            r.bits, r.modulus, r.p_true, r.x_bound, r.x0_true, r.verified, r.hg_ratio, r.hg_certified,
            r.lll.swaps, r.lll.vec_ops, r.wall_us, r.naive_box_ops, r.naive_sqrt_ops, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2
    j.push_str("  \"panel2_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p2.rows.len()));
    j.push_str(&format!("    \"verified_ec\": {},\n", p2_ver));
    j.push_str(&format!("    \"hg_cert_1\": {},\n", p2_hg1));
    j.push_str(&format!("    \"hg_cert_2\": {},\n", p2_hg2));
    j.push_str(&format!("    \"h1_vanishes_z\": {},\n", p2_z1));
    j.push_str(&format!("    \"h2_vanishes_z\": {},\n", p2_z2));
    j.push_str(&format!("    \"max_hg_ratio_1\": {:.6},\n", p2_max_hg1));
    j.push_str(&format!("    \"ols_vec_ops\": {},\n", fmt_ols(&p2.ols_vec_ops)));
    j.push_str(&format!("    \"ols_wall_us\": {}\n", fmt_ols(&p2.ols_wall_us)));
    j.push_str("  },\n");

    j.push_str("  \"panel2_rows\": [\n");
    for (idx, r) in p2.rows.iter().enumerate() {
        let comma = if idx + 1 == p2.rows.len() { "" } else { "," };
        j.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"n\":{},\"X\":{},\"x1\":{},\"x2\":{},\"r_hg_1\":{:.6},\"r_hg_2\":{:.6},\"hg_cert_1\":{},\"hg_cert_2\":{},\"z1\":{},\"z2\":{},\"verified\":{},\"swaps\":{},\"vec_ops\":{},\"wall_us\":{:.2}}}{}\n",
            r.bits, r.p, r.n, r.x_bound, r.x1, r.x2, r.res.r_hg_1, r.res.r_hg_2,
            r.res.hg_cert_1, r.res.hg_cert_2, r.res.h1_vanishes_planted, r.res.h2_vanishes_planted,
            r.res.verified_ec, r.res.lll.swaps, r.res.lll.vec_ops, r.res.wall_us, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 3
    j.push_str("  \"panel3_sweep_large_28_40b\": [\n");
    for (idx, s) in p3.sweep_large_28_40b.iter().enumerate() {
        let comma = if idx + 1 == p3.sweep_large_28_40b.len() { "" } else { "," };
        j.push_str(&format!(
            "    {{\"beta\":{:.4},\"n_curves\":{},\"hg_cert_1\":{},\"hg_cert_2\":{},\"cold_recoveries\":{},\"mean_r_hg_1\":{:.6},\"mean_r_hg_2\":{:.6},\"median_r_hg_1\":{:.6},\"max_r_hg_1\":{:.6}}}{}\n",
            s.beta, s.n_curves, s.hg_cert_1_count, s.hg_cert_2_count, s.cold_recoveries,
            s.mean_r_hg_1, s.mean_r_hg_2, s.median_r_hg_1, s.max_r_hg_1, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel3_sweep_cold_12_18b\": [\n");
    for (idx, s) in p3.sweep_cold_12_18b.iter().enumerate() {
        let comma = if idx + 1 == p3.sweep_cold_12_18b.len() { "" } else { "," };
        j.push_str(&format!(
            "    {{\"beta\":{:.4},\"n_curves\":{},\"hg_cert_1\":{},\"hg_cert_2\":{},\"cold_recoveries\":{},\"mean_r_hg_1\":{:.6},\"mean_r_hg_2\":{:.6},\"median_r_hg_1\":{:.6},\"max_r_hg_1\":{:.6}}}{}\n",
            s.beta, s.n_curves, s.hg_cert_1_count, s.hg_cert_2_count, s.cold_recoveries,
            s.mean_r_hg_1, s.mean_r_hg_2, s.median_r_hg_1, s.max_r_hg_1, comma
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"panel3_density_summary\": {\n");
    j.push_str(&format!("    \"total_cold_targets\": {},\n", p3.total_cold_targets));
    j.push_str("    \"betas\": [\n");
    for (b_idx, &beta) in p3.density_betas.iter().enumerate() {
        let comma = if b_idx + 1 == p3.density_betas.len() { "" } else { "," };
        let b12_hits: usize = p3.density_rows.iter().filter(|r| r.bits == 12).map(|r| r.hits[b_idx]).sum();
        let b12_tot: usize = p3.density_rows.iter().filter(|r| r.bits == 12).map(|r| r.targets).sum();
        let b18_hits: usize = p3.density_rows.iter().filter(|r| r.bits == 18).map(|r| r.hits[b_idx]).sum();
        let b18_tot: usize = p3.density_rows.iter().filter(|r| r.bits == 18).map(|r| r.targets).sum();
        j.push_str(&format!(
            "      {{\"beta\":{:.6},\"p12_rate\":{:.6},\"p18_rate\":{:.6},\"p12_hits\":{},\"p18_hits\":{},\"ols\":{}}}{}\n",
            beta,
            (b12_hits as f64) / (b12_tot.max(1) as f64),
            (b18_hits as f64) / (b18_tot.max(1) as f64),
            b12_hits,
            b18_hits,
            fmt_ols(&p3.density_ols[b_idx]),
            comma
        ));
    }
    j.push_str("    ]\n");
    j.push_str("  },\n");

    j.push_str("  \"panel3_density_rows\": [\n");
    for (idx, r) in p3.density_rows.iter().enumerate() {
        let comma = if idx + 1 == p3.density_rows.len() { "" } else { "," };
        j.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"n\":{},\"targets\":{},\"fb_sizes\":[{},{},{},{}],\"hits\":[{},{},{},{}]}}{}\n",
            r.bits, r.p, r.n, r.targets,
            r.fb_sizes[0], r.fb_sizes[1], r.fb_sizes[2], r.fb_sizes[3],
            r.hits[0], r.hits[1], r.hits[2], r.hits[3], comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 4
    j.push_str("  \"panel4_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p4.rows.len()));
    j.push_str(&format!("    \"total_rho_solves\": {},\n", p4.total_rho_solves));
    j.push_str(&format!("    \"total_rho_verified\": {},\n", p4.total_rho_verified));
    j.push_str(&format!("    \"max_rho_peak_bytes\": {},\n", max_rho_bytes));
    j.push_str(&format!("    \"cold_beta50_recoveries\": {},\n", p4.cold_beta50_recoveries));
    j.push_str(&format!("    \"total_ic_solves\": {},\n", p4.total_ic_solves));
    j.push_str(&format!("    \"total_ic_verified\": {},\n", p4.total_ic_verified));
    j.push_str(&format!("    \"rho_wins_vs_ic\": {},\n", p4.rho_wins_vs_ic));
    j.push_str(&format!("    \"bits_18_mean_rho_ops30\": {:.2},\n", b18_rho_ops));
    j.push_str(&format!("    \"bits_18_mean_ic_ops30\": {:.2},\n", b18_ic_ops));
    j.push_str(&format!("    \"bits_18_ic_over_rho_ratio\": {:.2},\n", b18_ic_over_rho));
    j.push_str(&format!("    \"rho_ols_steps\": {},\n", fmt_ols(&p4.rho_ols_steps)));
    j.push_str(&format!("    \"rho_ols_ops30\": {},\n", fmt_ols(&p4.rho_ols_ops30)));
    j.push_str(&format!("    \"ic_ols_trials\": {},\n", fmt_ols(&p4.ic_ols_trials)));
    j.push_str(&format!("    \"ic_ols_ops30\": {}\n", fmt_ols(&p4.ic_ols_ops30)));
    j.push_str("  },\n");

    j.push_str("  \"panel4_rows\": [\n");
    for (idx, r) in p4.rows.iter().enumerate() {
        let comma = if idx + 1 == p4.rows.len() { "" } else { "," };
        j.push_str(&format!(
            "    {{\"bits\":{},\"p\":{},\"n\":{},\"rho_ver\":{},\"rho_steps\":{:.2},\"rho_ops30\":{:.2},\"rho_us\":{:.2},\"rho_bytes\":{},\"cold_b50_rec\":{},\"ic_fb\":{},\"ic_rels\":{},\"ic_trials\":{},\"ic_ops30\":{},\"ic_us\":{:.2},\"ic_ver\":{}}}{}\n",
            r.bits, r.p, r.n, r.rho_verified, r.rho_mean_steps, r.rho_mean_ops30,
            r.rho_mean_wall_us, r.rho_peak_bytes, r.cold_beta50_recovered,
            r.ic_fb_size, r.ic_relations_needed, r.ic_harvest_trials, r.ic_ops30,
            r.ic_wall_us, r.ic_verified, comma
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create out dir");
        }
    }
    fs::write(&out_path, j).expect("write results.json");

    eprintln!(
        "Wave 88D complete in {:.3}s | P1 A1={}/24 (OLS={:.4}) A2={}/24 (OLS={:.4}) | P2 planted S3={}/28 (OLS={:.4}) | P4 rho={}/112 (OLS={:.4}) b50={}/28 IC={}/28 (OLS={:.4}) rho_wins={}/28",
        total_wall_s,
        a1_ver,
        p1.a1_ols_vec_ops.slope,
        a2_ver,
        p1.a2_ols_vec_ops.slope,
        p2_ver,
        p2.ols_vec_ops.slope,
        p4.total_rho_verified,
        p4.rho_ols_ops30.slope,
        p4.cold_beta50_recoveries,
        p4.total_ic_verified,
        p4.ic_ols_ops30.slope,
        p4.rho_wins_vs_ic,
    );
}
