#![forbid(unsafe_code)]

use prime_volcano_modpoly::{
    run_panel1, run_panel2, run_panel3, run_panel4, sample_cold_prime_order_corpus, OlsFit,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}, \"n\": {}}}",
        o.slope, o.intercept, o.r2, o.ci95_lo, o.ci95_hi, o.n
    )
}

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().expect("parse u64")
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing array {key}"));
    let rest = &json[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("parse u32"))
            }
        })
        .collect()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1;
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
            other => panic!("Unknown argument: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "Usage: prime_volcano_modpoly --seeds SEEDS.json --out results.json");

    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let s_p1_phi2 = parse_u64_field(&seeds_txt, "panel1_velu_phi2");
    let s_p1_phi3 = parse_u64_field(&seeds_txt, "panel1_velu_phi3");
    let s_p1_volc = parse_u64_field(&seeds_txt, "panel1_volcano_primes");
    let s_p2_primes = parse_u64_field(&seeds_txt, "panel2_ss_primes");
    let s_p2_targets = parse_u64_field(&seeds_txt, "panel2_ss_targets");
    let s_p3_curves = parse_u64_field(&seeds_txt, "panel3_cold_curves");
    let s_p3_leak = parse_u64_field(&seeds_txt, "panel3_leakage_rho");
    let s_p4_targets = parse_u64_field(&seeds_txt, "panel4_bench_targets");
    let s_p4_walks = parse_u64_field(&seeds_txt, "panel4_rho_walks");

    let p2_bits = parse_u32_array(&seeds_txt, "panel2_ss_prime_bits");
    let p2_claws = parse_u64_field(&seeds_txt, "claw_targets_per_prime") as usize;
    let p3_bits = parse_u32_array(&seeds_txt, "panel3_curve_bits");
    let core_cnt = parse_u64_field(&seeds_txt, "core_curve_count") as usize;
    let max_depth = parse_u64_field(&seeds_txt, "phi3_walk_max_depth") as usize;
    let min_emb = parse_u64_field(&seeds_txt, "min_embedding_degree");
    let leak_seeds = parse_u64_field(&seeds_txt, "leakage_rho_seeds_per_curve") as usize;
    let bench_targets = parse_u64_field(&seeds_txt, "bench_targets_per_curve") as usize;
    let push_steps = parse_u64_field(&seeds_txt, "phi3_pushforward_max_steps") as usize;

    let t_all = Instant::now();
    let t1 = Instant::now();
    let p1 = run_panel1(s_p1_phi2, s_p1_phi3, s_p1_volc);
    let p1_s = t1.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let p2 = run_panel2(&p2_bits, p2_claws, s_p2_primes, s_p2_targets);
    let p2_s = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let corpus = sample_cold_prime_order_corpus(&p3_bits, min_emb, s_p3_curves);
    let p3 = run_panel3(&corpus, max_depth, leak_seeds, s_p3_leak);
    let p3_s = t3.elapsed().as_secs_f64();

    let t4 = Instant::now();
    let p4 = run_panel4(&corpus[..core_cnt], bench_targets, push_steps, s_p4_targets, s_p4_walks);
    let p4_s = t4.elapsed().as_secs_f64();
    let total_s = t_all.elapsed().as_secs_f64();

    // Serialize exact JSON cleanly (zero external dependencies)
    let mut out = String::with_capacity(65_536);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-ISOGENY-VOLCANO-MODULAR-POLY-PHI-ELL-20261225\",\n");
    out.push_str("  \"expspec_id\": \"EXP-PMPV-001\",\n");
    out.push_str(&format!(
        "  \"timings_s\": {{\"panel1\": {:.4}, \"panel2\": {:.4}, \"panel3\": {:.4}, \"panel4\": {:.4}, \"total\": {:.4}}},\n",
        p1_s, p2_s, p3_s, p4_s, total_s
    ));

    // Panel 1 summary + volcanoes
    out.push_str(&format!(
        "  \"panel1_summary\": {{\n    \"velu_phi2_total\": {}, \"velu_phi2_exact\": {},\n    \"velu_phi3_total\": {}, \"velu_phi3_exact\": {},\n    \"volcanoes_total\": {}, \"volcanoes_all_ok\": {},\n    \"total_volcano_vertices\": {}, \"total_valuation_exact\": {}\n  }},\n",
        p1.velu_phi2_total,
        p1.velu_phi2_exact,
        p1.velu_phi3_total,
        p1.velu_phi3_exact,
        p1.volcanoes_total,
        p1.volcanoes_all_ok,
        p1.total_volcano_vertices,
        p1.total_valuation_exact
    ));
    out.push_str("  \"panel1_volcanoes\": [\n");
    for (i, v) in p1.volcanoes.iter().enumerate() {
        let comma = if i + 1 < p1.volcanoes.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"ell\": {}, \"height\": {}, \"crater\": \"{}\", \"d0\": {}, \"kronecker\": {}, \"p\": {}, \"j_crater\": {}, \"vertices\": {}, \"expected_vertices\": {}, \"crater_horiz_deg\": {}, \"expected_crater_horiz_deg\": {}, \"crater_total_deg\": {}, \"interior_count\": {}, \"interior_deg_ok\": {}, \"floor_count\": {}, \"floor_deg_ok\": {}, \"valuation_exact\": {}, \"all_laws_ok\": {}}}{}\n",
            v.ell, v.height, v.crater_name, v.d0, v.kronecker, v.p, v.j_crater,
            v.total_vertices, v.expected_vertices, v.crater_horiz_deg, v.expected_crater_horiz_deg,
            v.crater_total_deg, v.interior_count, v.interior_deg_ok, v.floor_count, v.floor_deg_ok,
            v.valuation_exact_matches, v.all_laws_ok, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 2 summary + primes
    let max_diam = p2.primes.iter().map(|r| r.diameter).max().unwrap_or(0);
    let mean_diam = p2.primes.iter().map(|r| r.diameter as f64).sum::<f64>() / p2.total_primes as f64;
    out.push_str(&format!(
        "  \"panel2_summary\": {{\n    \"total_primes\": {}, \"eichler_deuring_exact\": {},\n    \"total_vertices\": {}, \"total_regular3_vertices\": {}, \"total_floor_vertices\": {},\n    \"total_claw_targets\": {}, \"total_claw_verified\": {},\n    \"mean_diameter\": {:.4}, \"max_diameter\": {}\n  }},\n",
        p2.total_primes, p2.eichler_deuring_exact, p2.total_vertices, p2.total_regular3_vertices,
        p2.total_floor_vertices, p2.total_claw_targets, p2.total_claw_verified, mean_diam, max_diam
    ));
    out.push_str("  \"panel2_primes\": [\n");
    for (i, r) in p2.primes.iter().enumerate() {
        let comma = if i + 1 < p2.primes.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"bits\": {}, \"p\": {}, \"vertices\": {}, \"expected_ed\": {}, \"regular3\": {}, \"floor\": {}, \"diameter\": {}, \"claw_targets\": {}, \"claw_verified\": {}, \"mean_claw_len\": {:.4}, \"max_claw_len\": {}}}{}\n",
            r.bits, r.p, r.num_vertices, r.expected_eichler_deuring, r.regular3_vertices,
            r.floor_vertices, r.diameter, r.claw_targets, r.claw_verified, r.mean_claw_path_len,
            r.max_claw_path_len, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 3 summary + curves
    out.push_str(&format!(
        "  \"panel3_summary\": {{\n    \"total_curves\": {}, \"disc_mod8_eq5_count\": {}, \"phi2_zero_root_count\": {},\n    \"curves_with_phi3_roots\": {}, \"mod3_dichotomy_exact_count\": {},\n    \"total_phi3_neighbors_visited\": {}, \"total_phi3_tate_matches\": {}, \"total_phi3_emb_matches\": {},\n    \"total_weak_neighbors\": {}, \"total_velu_chain_steps\": {}, \"total_velu_pushforward_ok\": {},\n    \"leakage_rho_solves\": {}, \"leakage_rho_verified\": {},\n    \"r_phi3_roots_vs_rho\": {:.6}, \"r_v3_disc_vs_rho\": {:.6}, \"r_j_norm_vs_rho\": {:.6}, \"max_abs_r\": {:.6},\n    \"mi_bc_phi2\": {:.6}, \"mi_bc_phi3_has_root\": {:.6}, \"mi_bc_v3_ge2\": {:.6}, \"mi_bc_j_half\": {:.6}, \"max_mi_bc\": {:.6}\n  }},\n",
        p3.total_curves, p3.disc_mod8_eq5_count, p3.phi2_zero_root_count,
        p3.curves_with_phi3_roots, p3.mod3_dichotomy_exact_count,
        p3.total_phi3_neighbors_visited, p3.total_phi3_tate_matches, p3.total_phi3_emb_matches,
        p3.total_weak_neighbors, p3.total_velu_chain_steps, p3.total_velu_pushforward_ok,
        p3.leakage_rho_solves, p3.leakage_rho_verified,
        p3.r_phi3_roots_vs_rho, p3.r_v3_disc_vs_rho, p3.r_j_norm_vs_rho, p3.max_abs_r,
        p3.mi_bc_phi2, p3.mi_bc_phi3_has_root, p3.mi_bc_v3_ge2, p3.mi_bc_j_half, p3.max_mi_bc
    ));
    out.push_str("  \"panel3_curves\": [\n");
    for (i, c) in p3.curves.iter().enumerate() {
        let comma = if i + 1 < p3.curves.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"trace\": {}, \"p_mod3\": {}, \"t_mod3\": {}, \"disc_mod8\": {}, \"v3_disc\": {}, \"j\": {}, \"emb_deg\": {}, \"phi2_roots\": {}, \"phi3_roots\": {}, \"phi3_neighbors\": {}, \"tate_ok\": {}, \"emb_ok\": {}, \"weak\": {}, \"chain_steps\": {}, \"push_ok\": {}, \"mean_rho_ratio\": {:.6}}}{}\n",
            c.idx, c.bits, c.p, c.n, c.trace, c.p_mod3, c.t_mod3, c.disc_mod8, c.v3_disc,
            c.j, c.emb_deg, c.phi2_fp_roots, c.phi3_fp_roots_at_origin, c.phi3_component_visited,
            c.phi3_tate_order_matches, c.phi3_emb_deg_matches, c.phi3_weak_neighbors,
            c.phi3_velu_chain_steps, c.phi3_velu_pushforward_ok, c.mean_rho_ratio, comma
        ));
    }
    out.push_str("  ],\n");

    // Panel 4 summary + curves
    out.push_str(&format!(
        "  \"panel4_summary\": {{\n    \"total_curves\": {}, \"total_solves_per_arm\": {},\n    \"rho_verified\": {}, \"walk_rho_verified\": {}, \"weak_search_curves_found\": {},\n    \"max_rho_peak_bytes\": {},\n    \"ols_rho_ops30\": {},\n    \"ols_walk_rho_ops30\": {},\n    \"ols_pushed_rho_ops30\": {},\n    \"mean_overhead_ratio_all\": {:.6}, \"mean_overhead_ratio_walkable\": {:.6}, \"walk_slower_curves\": {}\n  }},\n",
        p4.total_curves, p4.total_solves_per_arm, p4.rho_verified, p4.walk_rho_verified,
        p4.weak_search_curves_found, p4.max_rho_peak_bytes,
        fmt_ols(&p4.ols_rho_ops30), fmt_ols(&p4.ols_walk_rho_ops30), fmt_ols(&p4.ols_pushed_rho_ops30),
        p4.mean_overhead_ratio_all, p4.mean_overhead_ratio_walkable, p4.walk_slower_curves
    ));
    out.push_str("  \"panel4_curves\": [\n");
    for (i, b) in p4.curves.iter().enumerate() {
        let comma = if i + 1 < p4.curves.len() { "," } else { "" };
        out.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"has_phi3\": {}, \"rho_verified\": {}, \"rho_mean_ops30\": {:.2}, \"rho_mean_wall_ms\": {:.4}, \"rho_peak_bytes\": {}, \"walk_rho_verified\": {}, \"walk_steps\": {}, \"walk_overhead_ops30\": {}, \"walk_rho_mean_ops30\": {:.2}, \"pushed_rho_mean_ops30\": {:.2}, \"walk_rho_mean_wall_ms\": {:.4}, \"overhead_ratio\": {:.4}, \"weak_nodes\": {}, \"weak_ops30\": {}, \"weak_found\": {}}}{}\n",
            b.idx, b.bits, b.p, b.n, b.has_phi3_roots, b.rho_verified, b.rho_mean_ops30,
            b.rho_mean_wall_ms, b.rho_peak_bytes, b.walk_rho_verified, b.walk_steps_taken,
            b.walk_overhead_ops30, b.walk_rho_mean_ops30, b.pushed_rho_mean_ops30, b.walk_rho_mean_wall_ms,
            b.overhead_ratio, b.weak_search_nodes, b.weak_search_ops30, b.weak_neighbors_found,
            comma
        ));
    }
    out.push_str("  ]\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, out).expect("write results.json");

    println!(
        "Wave 86C done in {:.3}s | P1: Phi2 {}/{} Phi3 {}/{} Volc {}/{} ({} vtx) | P2: SS {}/{} reg3 {}/{} claws {}/{} | P3: Phi2_zero {}/{} Tate {}/{} weak {} max|r|={:.4} maxMI={:.6} | P4: rho {}/{} walk {}/{} weak {}/{} ovh={:.2}x (walkable {:.2}x)",
        total_s,
        p1.velu_phi2_exact, p1.velu_phi2_total,
        p1.velu_phi3_exact, p1.velu_phi3_total,
        p1.volcanoes_all_ok, p1.volcanoes_total, p1.total_volcano_vertices,
        p2.eichler_deuring_exact, p2.total_primes,
        p2.total_regular3_vertices, p2.total_vertices,
        p2.total_claw_verified, p2.total_claw_targets,
        p3.phi2_zero_root_count, p3.total_curves,
        p3.total_phi3_tate_matches, p3.total_phi3_neighbors_visited,
        p3.total_weak_neighbors, p3.max_abs_r, p3.max_mi_bc,
        p4.rho_verified, p4.total_solves_per_arm,
        p4.walk_rho_verified, p4.total_solves_per_arm,
        p4.weak_search_curves_found, p4.total_curves,
        p4.mean_overhead_ratio_all, p4.mean_overhead_ratio_walkable
    );
}
