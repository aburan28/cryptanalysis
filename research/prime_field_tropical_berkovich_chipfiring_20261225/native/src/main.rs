#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use prime_tropical_berkovich::panel1_chipfiring::run_panel1a;
use prime_tropical_berkovich::panel1_tate::run_panel1b;
use prime_tropical_berkovich::panel2_good_red::run_panel2;
use prime_tropical_berkovich::panel3_tropical_semaev::{run_panel3, Panel3Config};

/// Minimal zero-dependency extractor for integer fields and arrays in `SEEDS.json`.
fn extract_u64(src: &str, key: &str) -> u64 {
    let pat = format!("\"{key}\"");
    let pos = src.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &src[pos + pat.len()..];
    let colon = rest.find(':').unwrap();
    let num_str: String = rest[colon + 1..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit())
        .collect();
    num_str.parse::<u64>().unwrap()
}

fn extract_u32_array(src: &str, section: &str, key: &str) -> Vec<u32> {
    let sec_pat = format!("\"{section}\"");
    let sec_pos = src
        .find(&sec_pat)
        .unwrap_or_else(|| panic!("missing section {section}"));
    let sub = &src[sec_pos..];
    let pat = format!("\"{key}\"");
    let pos = sub.find(&pat).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &sub[pos + pat.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest[lb..].find(']').unwrap();
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().unwrap())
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
                seeds_path = args[i + 1].clone();
                i += 2;
            }
            "--out" => {
                out_path = args[i + 1].clone();
                i += 2;
            }
            other => panic!("unknown flag: {other}"),
        }
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let t_total = Instant::now();
    let seeds_raw = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    let s_p1a_t = extract_u64(&seeds_raw, "panel1a_chipfiring_targets");
    let s_p1a_r = extract_u64(&seeds_raw, "panel1a_rho_baseline");
    let live_rho_max = extract_u64(&seeds_raw, "live_rho_max_order_bits") as u32;

    let s_p1b = extract_u64(&seeds_raw, "panel1b_tate_points");
    let tate_pairs = extract_u64(&seeds_raw, "pairs_per_curve") as usize;
    let tate_dlp = extract_u64(&seeds_raw, "dlp_targets_per_curve") as usize;

    let s_p2_c = extract_u64(&seeds_raw, "panel2_curve_gen");
    let s_p2_g = extract_u64(&seeds_raw, "panel2_graph_audit");
    let s_p2_p = extract_u64(&seeds_raw, "panel2_mi_perm_null");
    let p2_bits = extract_u32_array(&seeds_raw, "panel2_params", "bit_schedule");
    let p2_fb_u32 = extract_u32_array(&seeds_raw, "panel2_params", "factor_base_sizes");
    let p2_fb: Vec<usize> = p2_fb_u32.into_iter().map(|v| v as usize).collect();
    let p2_perm = extract_u64(&seeds_raw, "mi_perm_replicates") as usize;
    let p2_bins = extract_u64(&seeds_raw, "mi_bins") as usize;

    let s_p3_c = extract_u64(&seeds_raw, "panel3_curve_gen");
    let s_p3_s3 = extract_u64(&seeds_raw, "panel3_s3_sample");
    let s_p3_s4 = extract_u64(&seeds_raw, "panel3_s4_sample");
    let s_p3_eq = extract_u64(&seeds_raw, "panel3_eq_control");
    let p3_bits = extract_u32_array(&seeds_raw, "panel3_params", "bit_schedule");
    let p3_s3_n = extract_u64(&seeds_raw, "s3_pairs_per_curve") as usize;
    let p3_s4_n = extract_u64(&seeds_raw, "s4_tuples_per_curve") as usize;
    let p3_ells = extract_u32_array(&seeds_raw, "panel3_params", "ell_primes");
    let eq_s3_n = extract_u64(&seeds_raw, "eq_s3_triples_per_curve") as usize;
    let eq_s4_n = extract_u64(&seeds_raw, "eq_s4_quads_per_curve") as usize;

    let t1a = Instant::now();
    let p1a = run_panel1a(s_p1a_t, s_p1a_r, live_rho_max);
    let wall_p1a = t1a.elapsed().as_secs_f64();

    let t1b = Instant::now();
    let p1b = run_panel1b(s_p1b, tate_pairs, tate_dlp);
    let wall_p1b = t1b.elapsed().as_secs_f64();

    let t2 = Instant::now();
    let (p2_curves, p2_graphs) = run_panel2(s_p2_c, s_p2_g, s_p2_p, &p2_bits, &p2_fb, p2_bins, p2_perm);
    let wall_p2 = t2.elapsed().as_secs_f64();

    let t3 = Instant::now();
    let p3 = run_panel3(&Panel3Config {
        stream_curves: s_p3_c,
        stream_s3: s_p3_s3,
        stream_s4: s_p3_s4,
        stream_eq: s_p3_eq,
        bit_schedule: &p3_bits,
        s3_per_curve: p3_s3_n,
        s4_per_curve: p3_s4_n,
        ell_primes: &p3_ells,
        eq_s3_per_curve: eq_s3_n,
        eq_s4_per_curve: eq_s4_n,
    });
    let wall_p3 = t3.elapsed().as_secs_f64();
    let wall_total = t_total.elapsed().as_secs_f64();

    // Aggregate summaries
    let p1a_total = p1a.len();
    let p1a_verified = p1a
        .iter()
        .filter(|r| r.exact_match && r.laplacian_cert_verified && r.dhar_replay_verified)
        .count();
    let p1a_max_kappa_bits = p1a
        .iter()
        .map(|r| r.kappa_bits)
        .fold(0.0f64, f64::max);
    let p1a_max_speedup = p1a
        .iter()
        .map(|r| r.speedup_vs_expected_rho)
        .fold(0.0f64, f64::max);
    let p1a_max_wall_speedup = p1a
        .iter()
        .map(|r| r.speedup_wall_vs_expected_rho)
        .fold(0.0f64, f64::max);
    let p1a_max_ord_bits = p1a
        .iter()
        .map(|r| r.generator_order_bits)
        .fold(0.0f64, f64::max);
    let p1a_live_rho_count = p1a.iter().filter(|r| r.live_rho_verified == Some(true)).count();

    let p1b_pairs: usize = p1b.iter().map(|r| r.pairs_tested).sum();
    let p1b_hom_ok: usize = p1b.iter().map(|r| r.hom_verified).sum();
    let p1b_w_ok: usize = p1b.iter().map(|r| r.weierstrass_verified).sum();
    let p1b_dlp_tot: usize = p1b.iter().map(|r| r.dlp_targets).sum();
    let p1b_dlp_ok: usize = p1b.iter().map(|r| r.dlp_verified).sum();

    let p2_good_count = p2_curves.iter().filter(|c| c.good_reduction).count();
    let p2_h1_ok = p2_graphs.iter().filter(|g| g.h1_exact_match).count();
    let p2_new_rels: usize = p2_graphs.iter().map(|g| g.new_dlog_relations).sum();
    let p2_mean_abs_z_fiedler = p2_graphs.iter().map(|g| g.fiedler_mi_z.abs()).sum::<f64>()
        / (p2_graphs.len() as f64);
    let p2_mean_abs_z_potential = p2_graphs.iter().map(|g| g.potential_mi_z.abs()).sum::<f64>()
        / (p2_graphs.len() as f64);
    let p2_mean_abs_z_dhar = p2_graphs.iter().map(|g| g.dhar_mi_z.abs()).sum::<f64>()
        / (p2_graphs.len() as f64);
    let p2_mean_abs_z_all =
        (p2_mean_abs_z_fiedler + p2_mean_abs_z_potential + p2_mean_abs_z_dhar) / 3.0;

    let p3_s3_max_abs_z = p3
        .s3_stats
        .iter()
        .map(|s| s.z_score.abs())
        .fold(0.0f64, f64::max);
    let p3_s4_max_abs_z = p3
        .s4_stats
        .iter()
        .map(|s| s.z_score.abs())
        .fold(0.0f64, f64::max);
    let eq_s3_total: usize = p3.eq_controls.iter().map(|e| e.s3_triples).sum();
    let eq_s4_total: usize = p3.eq_controls.iter().map(|e| e.s4_quads).sum();
    let eq_s3_all_100 = p3
        .eq_controls
        .iter()
        .all(|e| e.s3_exact_zero == e.s3_triples && e.s3_kapranov_hits.iter().all(|&(_, h)| h == e.s3_triples));
    let eq_s4_all_100 = p3
        .eq_controls
        .iter()
        .all(|e| e.s4_exact_zero == e.s4_quads && e.s4_kapranov_hits.iter().all(|&(_, h)| h == e.s4_quads));

    // Serialize JSON cleanly
    let mut j = String::with_capacity(64 * 1024);
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"PRIME-TROPICAL-BERKOVICH-CHIPFIRING-20261225\",\n");
    j.push_str("  \"expspec_id\": \"EXP-PTBC-001\",\n");
    j.push_str(&format!(
        "  \"wall_s\": {{\"total\": {:.4}, \"panel1a\": {:.4}, \"panel1b\": {:.4}, \"panel2\": {:.4}, \"panel3\": {:.4}}},\n",
        wall_total, wall_p1a, wall_p1b, wall_p2, wall_p3
    ));

    // Panel 1A summary & instances
    j.push_str("  \"panel1a_summary\": {\n");
    j.push_str(&format!("    \"total_instances\": {p1a_total},\n"));
    j.push_str(&format!("    \"verified_instances\": {p1a_verified},\n"));
    j.push_str(&format!("    \"live_rho_verified\": {p1a_live_rho_count},\n"));
    j.push_str(&format!("    \"max_kappa_bits\": {p1a_max_kappa_bits:.4},\n"));
    j.push_str(&format!("    \"max_ord_bits\": {p1a_max_ord_bits:.4},\n"));
    j.push_str(&format!("    \"max_speedup_vs_expected_rho\": {p1a_max_speedup:.2},\n"));
    j.push_str(&format!("    \"max_wall_speedup_vs_expected_rho\": {p1a_max_wall_speedup:.2}\n"));
    j.push_str("  },\n");
    j.push_str("  \"panel1a_instances\": [\n");
    for (idx, r) in p1a.iter().enumerate() {
        let comma = if idx + 1 < p1a.len() { "," } else { "" };
        let lrho = match r.live_rho_ops {
            Some(v) => v.to_string(),
            None => "null".to_string(),
        };
        j.push_str(&format!(
            "    {{\"graph\": \"{}\", \"family\": \"{}\", \"v\": {}, \"e\": {}, \"g\": {}, \"kappa\": \"{}\", \"kappa_bits\": {:.3}, \"ord\": \"{}\", \"ord_bits\": {:.3}, \"target\": {}, \"k\": {}, \"k_rec\": {}, \"verified\": {}, \"poly_ops\": {}, \"poly_us\": {:.2}, \"dhar_add_us\": {:.2}, \"exp_rho_ops\": {:.2}, \"exp_rho_us\": {:.2}, \"live_rho_ops\": {}, \"speedup\": {:.2}, \"speedup_wall\": {:.2}}}{}\n",
            r.graph_name, r.family, r.num_vertices, r.num_edges, r.genus,
            r.kappa_dec, r.kappa_bits, r.generator_order_dec, r.generator_order_bits,
            r.target_idx, r.secret_k, r.recovered_k,
            r.exact_match && r.laplacian_cert_verified && r.dhar_replay_verified,
            r.poly_ops, r.poly_us, r.dhar_add_us, r.expected_rho_ops, r.expected_rho_us, lrho,
            r.speedup_vs_expected_rho, r.speedup_wall_vs_expected_rho, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 1B summary & curves
    j.push_str("  \"panel1b_summary\": {\n");
    j.push_str(&format!("    \"tate_curves\": {},\n", p1b.len()));
    j.push_str(&format!("    \"pairs_tested\": {p1b_pairs},\n"));
    j.push_str(&format!("    \"weierstrass_verified\": {p1b_w_ok},\n"));
    j.push_str(&format!("    \"hom_verified\": {p1b_hom_ok},\n"));
    j.push_str(&format!("    \"dlp_targets\": {p1b_dlp_tot},\n"));
    j.push_str(&format!("    \"dlp_verified\": {p1b_dlp_ok}\n"));
    j.push_str("  },\n");
    j.push_str("  \"panel1b_tate_curves\": [\n");
    for (idx, r) in p1b.iter().enumerate() {
        let comma = if idx + 1 < p1b.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"p\": {}, \"n\": {}, \"vp_delta\": {}, \"vp_j\": {}, \"pairs\": {}, \"weierstrass_ok\": {}, \"hom_ok\": {}, \"dlp_targets\": {}, \"dlp_ok\": {}}}{}\n",
            r.p, r.n, r.vp_delta, r.vp_j, r.pairs_tested, r.weierstrass_verified, r.hom_verified, r.dlp_targets, r.dlp_verified, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 2 summary, curves & graphs
    j.push_str("  \"panel2_summary\": {\n");
    j.push_str(&format!("    \"total_curves\": {},\n", p2_curves.len()));
    j.push_str(&format!("    \"good_reduction_curves\": {p2_good_count},\n"));
    j.push_str(&format!("    \"total_graphs\": {},\n", p2_graphs.len()));
    j.push_str(&format!("    \"h1_exact_matches\": {p2_h1_ok},\n"));
    j.push_str(&format!("    \"new_dlog_relations\": {p2_new_rels},\n"));
    j.push_str(&format!("    \"mean_abs_z_fiedler\": {p2_mean_abs_z_fiedler:.4},\n"));
    j.push_str(&format!("    \"mean_abs_z_potential\": {p2_mean_abs_z_potential:.4},\n"));
    j.push_str(&format!("    \"mean_abs_z_dhar\": {p2_mean_abs_z_dhar:.4},\n"));
    j.push_str(&format!("    \"mean_abs_z_all\": {p2_mean_abs_z_all:.4}\n"));
    j.push_str("  },\n");
    j.push_str("  \"panel2_curves\": [\n");
    for (idx, c) in p2_curves.iter().enumerate() {
        let comma = if idx + 1 < p2_curves.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"vp_delta\": {}, \"vp_j\": {}, \"good_red\": {}, \"dual_v\": {}, \"dual_jac\": {}}}{}\n",
            c.curve_idx, c.bits, c.p, c.a, c.b, c.order, c.vp_delta, c.vp_j, c.good_reduction, c.dual_graph_vertices, c.dual_graph_jac_order, comma
        ));
    }
    j.push_str("  ],\n");
    j.push_str("  \"panel2_graphs\": [\n");
    for (idx, g) in p2_graphs.iter().enumerate() {
        let comma = if idx + 1 < p2_graphs.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"curve\": {}, \"bits\": {}, \"fb\": {}, \"topo\": \"{}\", \"e\": {}, \"c\": {}, \"inc_rk\": {}, \"h1\": {}, \"exp_h1\": {}, \"h1_ok\": {}, \"jac_log2\": {:.3}, \"exact_jac\": {}, \"new_rels\": {}, \"f_z\": {:.3}, \"p_z\": {:.3}, \"d_z\": {:.3}}}{}\n",
            g.curve_idx, g.bits, g.fb_size, g.topology, g.num_edges, g.components,
            g.incidence_rank, g.h1_rank, g.expected_h1, g.h1_exact_match,
            g.jac_log2_order, g.jac_exact_checked, g.new_dlog_relations,
            g.fiedler_mi_z, g.potential_mi_z, g.dhar_mi_z, comma
        ));
    }
    j.push_str("  ],\n");

    // Panel 3 summary, E(Q) positive controls & S_3/S_4 stats
    j.push_str("  \"panel3_summary\": {\n");
    j.push_str(&format!("    \"fp_curves\": {},\n", p3.curves.len()));
    j.push_str(&format!("    \"s3_genuine\": {},\n", p3.total_s3_genuine));
    j.push_str(&format!("    \"s3_random\": {},\n", p3.total_s3_random));
    j.push_str(&format!("    \"s4_genuine\": {},\n", p3.total_s4_genuine));
    j.push_str(&format!("    \"s4_random\": {},\n", p3.total_s4_random));
    j.push_str(&format!("    \"s3_max_abs_z\": {p3_s3_max_abs_z:.4},\n"));
    j.push_str(&format!("    \"s4_max_abs_z\": {p3_s4_max_abs_z:.4},\n"));
    j.push_str(&format!("    \"mean_s3_logp_quotient\": {:.4},\n", p3.mean_s3_logp_quotient));
    j.push_str(&format!("    \"eq_s3_total\": {eq_s3_total},\n"));
    j.push_str(&format!("    \"eq_s3_all_100pct\": {eq_s3_all_100},\n"));
    j.push_str(&format!("    \"eq_s4_total\": {eq_s4_total},\n"));
    j.push_str(&format!("    \"eq_s4_all_100pct\": {eq_s4_all_100}\n"));
    j.push_str("  },\n");

    j.push_str("  \"panel3_eq_controls\": [\n");
    for (idx, e) in p3.eq_controls.iter().enumerate() {
        let comma = if idx + 1 < p3.eq_controls.len() { "," } else { "" };
        let fmt_pairs = |v: &[(u32, usize)]| -> String {
            v.iter()
                .map(|(l, h)| format!("\"{l}\": {h}"))
                .collect::<Vec<_>>()
                .join(", ")
        };
        j.push_str(&format!(
            "    {{\"curve\": \"{}\", \"s3_n\": {}, \"s3_zero\": {}, \"s3_hits\": {{{}}}, \"s3_rand_hits\": {{{}}}, \"s4_n\": {}, \"s4_zero\": {}, \"s4_hits\": {{{}}}, \"s4_rand_hits\": {{{}}}}}{}\n",
            e.curve_name,
            e.s3_triples,
            e.s3_exact_zero,
            fmt_pairs(&e.s3_kapranov_hits),
            fmt_pairs(&e.s3_rand_kapranov_hits),
            e.s4_quads,
            e.s4_exact_zero,
            fmt_pairs(&e.s4_kapranov_hits),
            fmt_pairs(&e.s4_rand_kapranov_hits),
            comma
        ));
    }
    j.push_str("  ],\n");

    let write_stats = |buf: &mut String, name: &str, stats: &[prime_tropical_berkovich::panel3_tropical_semaev::TwoPropStat], trailing: bool| {
        buf.push_str(&format!("  \"{name}\": [\n"));
        for (idx, s) in stats.iter().enumerate() {
            let comma = if idx + 1 < stats.len() { "," } else { "" };
            buf.push_str(&format!(
                "    {{\"channel\": \"{}\", \"hits_gen\": {}, \"n_gen\": {}, \"rate_gen\": {:.6}, \"hits_rand\": {}, \"n_rand\": {}, \"rate_rand\": {:.6}, \"z\": {:.4}, \"chi2\": {:.4}}}{}\n",
                s.label, s.hits_gen, s.n_gen, s.rate_gen, s.hits_rand, s.n_rand, s.rate_rand, s.z_score, s.chi2, comma
            ));
        }
        buf.push_str(if trailing { "  ],\n" } else { "  ]\n" });
    };
    write_stats(&mut j, "panel3_s3_stats", &p3.s3_stats, true);
    write_stats(&mut j, "panel3_s4_stats", &p3.s4_stats, true);

    j.push_str("  \"panel3_curves\": [\n");
    for (idx, c) in p3.curves.iter().enumerate() {
        let comma = if idx + 1 < p3.curves.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"s3_ok\": {}, \"s3_logp_q\": {:.4}, \"s4_ok\": {}, \"s4_mons\": {}}}{}\n",
            c.curve_idx, c.bits, c.p, c.order, c.s3_mod_p_zero, c.s3_mean_logp_quotient, c.s4_mod_p_zero, c.s4_num_monomials, comma
        ));
    }
    j.push_str("  ]\n");
    j.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("failed to create output dir");
    }
    fs::write(&out_path, j).expect("failed to write output JSON");
    eprintln!(
        "Wave 58A complete in {:.3}s | P1A: {}/{} (max {:.1}b, ord {:.1}b, ops {:.0}x, wall {:.0}x) | P1B: {}/{} hom, {}/{} dlp | P2: {}/{} good-red, {}/{} H1, {} new rels, mean|Z|={:.3} | P3: E(Q) 100%=({}/{}), S3 max|Z|={:.3}, S4 max|Z|={:.3}",
        wall_total,
        p1a_verified,
        p1a_total,
        p1a_max_kappa_bits,
        p1a_max_ord_bits,
        p1a_max_speedup,
        p1a_max_wall_speedup,
        p1b_hom_ok,
        p1b_pairs,
        p1b_dlp_ok,
        p1b_dlp_tot,
        p2_good_count,
        p2_curves.len(),
        p2_h1_ok,
        p2_graphs.len(),
        p2_new_rels,
        p2_mean_abs_z_all,
        eq_s3_all_100,
        eq_s4_all_100,
        p3_s3_max_abs_z,
        p3_s4_max_abs_z
    );
}
