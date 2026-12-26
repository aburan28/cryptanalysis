#![forbid(unsafe_code)]

use prime_csidh_hidden_shift::{
    CrsSpec, OlsFit, generate_cold_curves, run_panel1, run_panel2, run_panel3, run_panel4,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn extract_u64(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("colon after key");
    let after = rest[colon + 1..].trim_start();
    let num_str: String = after
        .chars()
        .take_while(|c| c.is_ascii_digit())
        .collect();
    num_str.parse::<u64>().unwrap_or_else(|_| panic!("bad u64 for {key}"))
}

fn extract_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("[");
    let rb = rest[lb..].find(']').expect("]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().expect("u32 element"))
        .collect()
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("[");
    let rb = rest[lb..].find(']').expect("]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("u64 element"))
        .collect()
}

fn extract_crs_specs(json: &str) -> Vec<CrsSpec> {
    let needle = "\"panel2_crs_specs\"";
    let pos = json.find(needle).expect("panel2_crs_specs");
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("[");
    let rb = rest[lb..].find(']').expect("]");
    let inner = &rest[lb + 1..lb + rb];
    let mut out = Vec::new();
    let mut cursor = inner;
    while let Some(ob) = cursor.find('{') {
        let cb = cursor[ob..].find('}').expect("}");
        let obj = &cursor[ob + 1..ob + cb];
        let disc = {
            let dp = obj.find("\"disc\"").expect("disc");
            let r = &obj[dp + 6..];
            let col = r.find(':').expect(":");
            let s: String = r[col + 1..]
                .trim_start()
                .chars()
                .take_while(|c| *c == '-' || c.is_ascii_digit())
                .collect();
            s.parse::<i64>().expect("disc i64")
        };
        let v = extract_u64(obj, "v") as i64;
        let target_bits = extract_u64(obj, "target_bits") as u32;
        out.push(CrsSpec {
            disc,
            v,
            target_bits,
        });
        cursor = &cursor[ob + cb + 1..];
    }
    out
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci95_low, fit.ci95_high
    )
}

fn fmt_u64_vec(v: &[u64]) -> String {
    let items: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", items.join(", "))
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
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
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "--seeds required");
    assert!(!out_path.is_empty(), "--out required");

    let t_total = Instant::now();
    let seeds_json = fs::read_to_string(&seeds_path).expect("read seeds json");

    let s_p1_primes = extract_u64(&seeds_json, "panel1_csidh_primes");
    let s_p1_actions = extract_u64(&seeds_json, "panel1_csidh_actions");
    let s_p1_rels = extract_u64(&seeds_json, "panel1_csidh_relations");
    let s_p2_curves = extract_u64(&seeds_json, "panel2_crs_curves");
    let s_p2_targets = extract_u64(&seeds_json, "panel2_crs_targets");
    let s_p3_curves = extract_u64(&seeds_json, "panel3_cold_curves");
    let s_p3_iso = extract_u64(&seeds_json, "panel3_isogeny_checks");
    let s_p3_leak = extract_u64(&seeds_json, "panel3_leakage_targets");
    let s_p4_targets = extract_u64(&seeds_json, "panel4_rho_targets");
    let s_p4_walks = extract_u64(&seeds_json, "panel4_rho_walks");

    let p1_bits = extract_u32_array(&seeds_json, "panel1_csidh_target_bits");
    let p2_specs = extract_crs_specs(&seeds_json);
    let p3_bits = extract_u32_array(&seeds_json, "panel3_curve_bits");
    let small_ells = extract_u64_array(&seeds_json, "small_torsion_primes");
    let targets_per_curve = extract_u64(&seeds_json, "targets_per_curve") as usize;
    let k_checks_per_curve = extract_u64(&seeds_json, "isogeny_k_checks_per_curve") as usize;
    let seeds_per_curve = extract_u64(&seeds_json, "seeds_per_curve") as usize;

    let p1 = run_panel1(&p1_bits, s_p1_primes, s_p1_actions, s_p1_rels);
    let p2 = run_panel2(&p2_specs, s_p2_curves, s_p2_targets);
    let cold_curves = generate_cold_curves(&p3_bits, s_p3_curves);
    let p3 = run_panel3(
        &cold_curves,
        &small_ells,
        targets_per_curve,
        k_checks_per_curve,
        s_p3_iso,
        s_p3_leak,
    );
    let p4 = run_panel4(
        &cold_curves,
        &small_ells,
        seeds_per_curve,
        s_p4_targets,
        s_p4_walks,
    );

    let total_wall_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    let mut p1_rows_json = Vec::new();
    for r in &p1.rows {
        p1_rows_json.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"ells\": {}, \"class_num\": {}, \"comm_passed\": {}, \"comm_total\": {}, \"twist_passed\": {}, \"twist_total\": {}, \"hidden_shift_passed\": {}, \"hidden_shift_total\": {}, \"mitm_verified\": {}, \"mitm_steps\": {}, \"smooth_rels_found\": {}, \"smooth_rels_verified_cl\": {}, \"smooth_rels_verified_mont\": {}, \"smooth_dlp_verified\": {}, \"smooth_norm_ops\": {}}}",
            r.bits,
            r.p,
            fmt_u64_vec(&r.ells),
            r.class_num,
            r.comm_checks_passed,
            r.comm_checks_total,
            r.twist_checks_passed,
            r.twist_checks_total,
            r.hidden_shift_checks_passed,
            r.hidden_shift_checks_total,
            r.mitm_verified,
            r.mitm_steps,
            r.smooth_rels_found,
            r.smooth_rels_verified_cl,
            r.smooth_rels_verified_mont,
            r.smooth_dlp_verified,
            r.smooth_norm_ops
        ));
    }

    let mut p2_rows_json = Vec::new();
    for r in &p2.rows {
        p2_rows_json.push(format!(
            "    {{\"disc\": {}, \"v\": {}, \"bits\": {}, \"p\": {}, \"trace_t\": {}, \"class_num\": {}, \"orbit_len\": {}, \"disc_over_p\": {:.6}, \"roundtrip_duality_ok\": {}, \"secret_s\": {}, \"mitm_verified\": {}, \"mitm_steps\": {}, \"sqrt_p\": {:.4}, \"speedup_vs_sqrt_p\": {:.4}}}",
            r.disc,
            r.v,
            r.bits,
            r.p,
            r.trace_t,
            r.class_num,
            r.orbit_len,
            r.disc_over_p,
            r.roundtrip_duality_ok,
            r.secret_s,
            r.mitm_verified,
            r.mitm_steps,
            r.sqrt_p,
            r.speedup_vs_sqrt_p
        ));
    }

    let mut p3_rows_json = Vec::new();
    for r in &p3.rows {
        p3_rows_json.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order_n\": {}, \"trace_t\": {}, \"abs_delta_pi\": {}, \"delta_over_p\": {:.6}, \"class_num_pi\": {}, \"rational_ell_torsion_hits\": {}, \"twist_ell_torsion_hits\": {}, \"phi3_fp_roots\": {}, \"elkies_split_count\": {}, \"cold_twist_velu3_k_passed\": {}, \"cold_twist_velu3_k_total\": {}, \"matched_iso_k_passed\": {}, \"matched_iso_k_total\": {}}}",
            r.bits,
            r.p,
            r.a,
            r.b,
            r.order_n,
            r.trace_t,
            r.abs_delta_pi,
            r.delta_over_p,
            r.class_num_pi,
            r.rational_ell_torsion_hits,
            r.twist_ell_torsion_hits,
            r.phi3_fp_roots,
            r.elkies_split_count,
            r.cold_twist_velu3_k_checks_passed,
            r.cold_twist_velu3_k_checks_total,
            r.matched_iso_k_checks_passed,
            r.matched_iso_k_checks_total
        ));
    }

    let mut p4_rows_json = Vec::new();
    for r in &p4.rows {
        p4_rows_json.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"order_n\": {}, \"rho_verified\": {}, \"rho_total\": {}, \"rho_mean_ops\": {:.4}, \"rho_restarts\": {}, \"csidh_velu_probe_solved\": {}, \"isogeny_k_transfer_probe_solved\": {}}}",
            r.bits,
            r.p,
            r.order_n,
            r.rho_verified,
            r.rho_total,
            r.rho_mean_ops,
            r.rho_restarts,
            r.csidh_velu_probe_solved,
            r.isogeny_k_transfer_probe_solved
        ));
    }

    let json_out = format!(
        "{{\n  \"study_id\": \"PRIME-COMMUTATIVE-ISOGENY-CSIDH-HIDDEN-SHIFT-VS-ECDLP-20261225\",\n  \"total_wall_ms\": {:.3},\n  \"panel1_summary\": {{\n    \"total_primes\": {},\n    \"comm_passed\": {},\n    \"comm_total\": {},\n    \"twist_passed\": {},\n    \"twist_total\": {},\n    \"hidden_shift_passed\": {},\n    \"hidden_shift_total\": {},\n    \"mitm_verified\": {},\n    \"smooth_dlp_verified\": {},\n    \"total_smooth_rels\": {},\n    \"total_smooth_rels_verified_cl\": {},\n    \"total_smooth_rels_verified_mont\": {},\n    \"mitm_steps_ols\": {},\n    \"smooth_norm_ops_ols\": {},\n    \"wall_ms\": {:.3}\n  }},\n  \"panel1_rows\": [\n{}\n  ],\n  \"panel2_summary\": {{\n    \"total_curves\": {},\n    \"duality_verified\": {},\n    \"mitm_verified\": {},\n    \"max_orbit_len\": {},\n    \"max_mitm_steps\": {},\n    \"mean_mitm_steps\": {:.4},\n    \"mean_speedup_vs_sqrt_p\": {:.4},\n    \"max_disc_over_p\": {:.6},\n    \"wall_ms\": {:.3}\n  }},\n  \"panel2_rows\": [\n{}\n  ],\n  \"panel3_summary\": {{\n    \"total_curves\": {},\n    \"total_curve_ell_pairs\": {},\n    \"rational_ell_torsion_curves\": {},\n    \"rational_ell_torsion_pairs\": {},\n    \"twist_ell_torsion_pairs\": {},\n    \"mean_delta_over_p\": {:.6},\n    \"min_delta_over_p\": {:.6},\n    \"mean_class_num_pi\": {:.4},\n    \"curves_with_phi3_fp_roots\": {},\n    \"cold_twist_velu3_curves\": {},\n    \"cold_twist_velu3_k_passed\": {},\n    \"cold_twist_velu3_k_total\": {},\n    \"matched_iso_k_passed\": {},\n    \"matched_iso_k_total\": {},\n    \"total_cold_targets\": {},\n    \"auc_twist_half\": {:.6},\n    \"auc_smooth_half\": {:.6},\n    \"auc_dihedral_half\": {:.6},\n    \"mi_bc_twist_parity\": {:.6},\n    \"mi_bc_smooth_parity\": {:.6},\n    \"mi_bc_dihedral_parity\": {:.6},\n    \"wall_ms\": {:.3}\n  }},\n  \"panel3_rows\": [\n{}\n  ],\n  \"panel4_summary\": {{\n    \"total_curves\": {},\n    \"total_rho_solves\": {},\n    \"rho_verified\": {},\n    \"rho_total_restarts\": {},\n    \"rho_ops_ols\": {},\n    \"rho_mean_s_ratio\": {:.6},\n    \"csidh_velu_probe_solves\": {},\n    \"isogeny_k_transfer_probe_solves\": {},\n    \"wall_ms\": {:.3}\n  }},\n  \"panel4_rows\": [\n{}\n  ]\n}}\n",
        total_wall_ms,
        p1.total_primes,
        p1.comm_passed,
        p1.comm_total,
        p1.twist_passed,
        p1.twist_total,
        p1.hidden_shift_passed,
        p1.hidden_shift_total,
        p1.mitm_verified,
        p1.smooth_dlp_verified,
        p1.total_smooth_rels,
        p1.total_smooth_rels_verified_cl,
        p1.total_smooth_rels_verified_mont,
        fmt_ols(&p1.mitm_steps_ols),
        fmt_ols(&p1.smooth_norm_ops_ols),
        p1.wall_ms,
        p1_rows_json.join(",\n"),
        p2.total_curves,
        p2.duality_verified,
        p2.mitm_verified,
        p2.max_orbit_len,
        p2.max_mitm_steps,
        p2.mean_mitm_steps,
        p2.mean_speedup_vs_sqrt_p,
        p2.max_disc_over_p,
        p2.wall_ms,
        p2_rows_json.join(",\n"),
        p3.total_curves,
        p3.total_curve_ell_pairs,
        p3.rational_ell_torsion_curves,
        p3.rational_ell_torsion_pairs,
        p3.twist_ell_torsion_pairs,
        p3.mean_delta_over_p,
        p3.min_delta_over_p,
        p3.mean_class_num_pi,
        p3.curves_with_phi3_fp_roots,
        p3.cold_twist_velu3_curves,
        p3.cold_twist_velu3_k_passed,
        p3.cold_twist_velu3_k_total,
        p3.matched_iso_k_passed,
        p3.matched_iso_k_total,
        p3.total_cold_targets,
        p3.auc_twist_half,
        p3.auc_smooth_half,
        p3.auc_dihedral_half,
        p3.mi_bc_twist_parity,
        p3.mi_bc_smooth_parity,
        p3.mi_bc_dihedral_parity,
        p3.wall_ms,
        p3_rows_json.join(",\n"),
        p4.total_curves,
        p4.total_rho_solves,
        p4.rho_verified,
        p4.rho_total_restarts,
        fmt_ols(&p4.rho_ops_ols),
        p4.rho_mean_s_ratio,
        p4.csidh_velu_probe_solves,
        p4.isogeny_k_transfer_probe_solves,
        p4.wall_ms,
        p4_rows_json.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out parent");
    }
    fs::write(&out_path, json_out).expect("write results json");

    eprintln!(
        "DONE in {:.1} ms | P1 CSIDH: {}/{} MITM (slope {:.4}) {}/{} smooth-Cl (slope {:.4}) | P2 CRS: {}/{} MITM (max {} steps, {:.1}x vs sqrt(p)) | P3 Cold: {}/{} ell-torsion, delta/p={:.3}, iso-k={}/{}+{}/{}, AUC=({:.4},{:.4},{:.4}) | P4 Rho: {}/{} (slope {:.4}), probes={}/{} & {}/{}",
        total_wall_ms,
        p1.mitm_verified,
        p1.total_primes,
        p1.mitm_steps_ols.slope,
        p1.smooth_dlp_verified,
        p1.total_primes,
        p1.smooth_norm_ops_ols.slope,
        p2.mitm_verified,
        p2.total_curves,
        p2.max_mitm_steps,
        p2.mean_speedup_vs_sqrt_p,
        p3.rational_ell_torsion_pairs,
        p3.total_curve_ell_pairs,
        p3.mean_delta_over_p,
        p3.cold_twist_velu3_k_passed,
        p3.cold_twist_velu3_k_total,
        p3.matched_iso_k_passed,
        p3.matched_iso_k_total,
        p3.auc_twist_half,
        p3.auc_smooth_half,
        p3.auc_dihedral_half,
        p4.rho_verified,
        p4.total_rho_solves,
        p4.rho_ops_ols.slope,
        p4.csidh_velu_probe_solves,
        p4.total_curves,
        p4.isogeny_k_transfer_probe_solves,
        p4.total_curves,
    );
}
