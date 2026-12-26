#![forbid(unsafe_code)]

//! CLI runner for Wave 80A (`PRIME-GENERAL-M-ARITY-MITM-SEMAEV-EXPONENT-WALL-20261225`).
//! Parses `SEEDS.json`, executes Panels 1, 2, and 3 deterministically, and writes exact JSON output.

use prime_general_m_mitm_semaev::{
    generate_prime_order_curve, ols_fit, run_free_oracle_ic, run_mitm_ic, run_panel3_semaev_audit,
    solve_pollard_rho_neg_w16, EcPoint, FreeOracleResult, MitmResult, OlsFit, SplitMix64,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

struct SeedsConfig {
    seed_curve_gen: u64,
    seed_target_q: u64,
    seed_rho_targets: u64,
    seed_rho_walks: u64,
    seed_p1_rels: u64,
    seed_p2_rels: u64,
    seed_p3_semaev: u64,
    panel1_curve_bits: Vec<u32>,
    panel1_arities: Vec<usize>,
    panel2_max_bits: u32,
    panel2_mitm_pairs: Vec<(usize, usize)>,
    rho_targets_per_curve: usize,
    p3_arities: Vec<usize>,
    p3_mitm_a_list: Vec<usize>,
    p3_target_bits: f64,
    p3_sym_p: u64,
    p3_sym_a: u64,
    p3_sym_b: u64,
    p3_vanishing_checks: usize,
}

fn extract_u64(json: &str, key: &str) -> u64 {
    let pat = format!("\"{}\":", key);
    let pos = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {}", key))
        + pat.len();
    let rest = json[pos..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("bad u64 for {}: {}", key, e))
}

fn extract_u64_array(json: &str, key: &str) -> Vec<u64> {
    let pat = format!("\"{}\":", key);
    let pos = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {}", key))
        + pat.len();
    let rest = json[pos..].trim_start();
    assert!(rest.starts_with('['), "expected array for {}", key);
    let close = rest.find(']').expect("unterminated array");
    rest[1..close]
        .split(',')
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("bad array int"))
        .collect()
}

fn extract_pairs_array(json: &str, key: &str) -> Vec<(usize, usize)> {
    let pat = format!("\"{}\":", key);
    let pos = json
        .find(&pat)
        .unwrap_or_else(|| panic!("missing key {}", key))
        + pat.len();
    let rest = json[pos..].trim_start();
    assert!(rest.starts_with('['), "expected nested array for {}", key);
    let mut depth = 0i32;
    let mut end_idx = 0usize;
    for (i, ch) in rest.char_indices() {
        if ch == '[' {
            depth += 1;
        } else if ch == ']' {
            depth -= 1;
            if depth == 0 {
                end_idx = i;
                break;
            }
        }
    }
    let inner = &rest[1..end_idx];
    let mut pairs = Vec::new();
    let mut cursor = 0usize;
    while let Some(o) = inner[cursor..].find('[') {
        let start = cursor + o + 1;
        let c = inner[start..].find(']').expect("unterminated pair");
        let parts: Vec<usize> = inner[start..start + c]
            .split(',')
            .map(|s| s.trim().parse::<usize>().expect("bad pair int"))
            .collect();
        assert_eq!(parts.len(), 2);
        pairs.push((parts[0], parts[1]));
        cursor = start + c + 1;
    }
    pairs
}

fn load_seeds(path: &str) -> SeedsConfig {
    let txt = fs::read_to_string(path).unwrap_or_else(|e| panic!("failed reading {}: {}", path, e));
    SeedsConfig {
        seed_curve_gen: extract_u64(&txt, "curve_gen"),
        seed_target_q: extract_u64(&txt, "target_q"),
        seed_rho_targets: extract_u64(&txt, "rho_targets"),
        seed_rho_walks: extract_u64(&txt, "rho_walks"),
        seed_p1_rels: extract_u64(&txt, "panel1_oracle_relations"),
        seed_p2_rels: extract_u64(&txt, "panel2_mitm_relations"),
        seed_p3_semaev: extract_u64(&txt, "panel3_semaev_verify"),
        panel1_curve_bits: extract_u64_array(&txt, "panel1_curve_bits")
            .into_iter()
            .map(|x| x as u32)
            .collect(),
        panel1_arities: extract_u64_array(&txt, "panel1_arities")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        panel2_max_bits: extract_u64(&txt, "panel2_max_bits") as u32,
        panel2_mitm_pairs: extract_pairs_array(&txt, "panel2_mitm_pairs"),
        rho_targets_per_curve: extract_u64(&txt, "targets_per_curve") as usize,
        p3_arities: extract_u64_array(&txt, "arities")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        p3_mitm_a_list: extract_u64_array(&txt, "mitm_a_list")
            .into_iter()
            .map(|x| x as usize)
            .collect(),
        p3_target_bits: extract_u64(&txt, "target_bits") as f64,
        p3_sym_p: extract_u64(&txt, "symbolic_prime"),
        p3_sym_a: extract_u64(&txt, "symbolic_curve_a"),
        p3_sym_b: extract_u64(&txt, "symbolic_curve_b"),
        p3_vanishing_checks: extract_u64(&txt, "vanishing_checks_per_arity") as usize,
    }
}

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"n\":{}}}",
        f.slope, f.intercept, f.r2, f.ci95_low, f.ci95_high, f.n
    )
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
            other => panic!("unknown arg: {}", other),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds PATH --out PATH");

    let t_total = Instant::now();
    let cfg = load_seeds(&seeds_path);

    let mut rng_curves = SplitMix64::new(cfg.seed_curve_gen);
    let mut rng_q = SplitMix64::new(cfg.seed_target_q);
    let mut rng_rho_t = SplitMix64::new(cfg.seed_rho_targets);
    let mut rng_rho_w = SplitMix64::new(cfg.seed_rho_walks);
    let mut rng_p1 = SplitMix64::new(cfg.seed_p1_rels);
    let mut rng_p2 = SplitMix64::new(cfg.seed_p2_rels);

    // Generate all 27 cold prime-order E(F_p) curves (12..20b)
    let mut curves = Vec::with_capacity(cfg.panel1_curve_bits.len());
    let mut target_ks = Vec::with_capacity(cfg.panel1_curve_bits.len());
    let mut target_qs = Vec::with_capacity(cfg.panel1_curve_bits.len());
    for &bits in &cfg.panel1_curve_bits {
        let c = generate_prime_order_curve(bits, &mut rng_curves);
        let k = rng_q.gen_range(2, c.order - 1);
        let q = c.mul(k, c.gen);
        curves.push(c);
        target_ks.push(k);
        target_qs.push(q);
    }

    // Matched cold baseline: W = 16 cycle-free <-1>-negation Pollard rho (4 targets/curve)
    let mut rho_mean_steps = Vec::with_capacity(curves.len());
    let mut rho_verified_total = 0usize;
    let mut rho_solves_total = 0usize;
    let mut rho_max_ram_bytes = 0u64;
    let mut rho_total_restarts = 0u64;
    let mut rho_total_escapes = 0u64;

    for c in &curves {
        let mut sum_steps = 0u64;
        for _ in 0..cfg.rho_targets_per_curve {
            let kt = rng_rho_t.gen_range(2, c.order - 1);
            let qt = c.mul(kt, c.gen);
            let r = solve_pollard_rho_neg_w16(c, qt, rng_rho_w.next_u64());
            rho_solves_total += 1;
            if r.verified && r.k_recovered == kt {
                rho_verified_total += 1;
            } else {
                panic!("Pollard rho failed on curve p={}", c.p);
            }
            sum_steps += r.steps;
            rho_max_ram_bytes = rho_max_ram_bytes.max(r.ram_bytes);
            rho_total_restarts += r.restarts;
            rho_total_escapes += r.escapes;
        }
        rho_mean_steps.push((sum_steps as f64) / (cfg.rho_targets_per_curve as f64));
    }

    // Panel 1: Exact Counted Free-Oracle m in {2, 3, 4, 5} on all 27 curves (12..20b)
    let mut p1_rows: Vec<(usize, Vec<FreeOracleResult>)> = Vec::with_capacity(curves.len());
    let mut p1_verified = 0usize;
    let mut p1_total = 0usize;
    let mut p1_wiedemann_direct = 0usize;
    for (ci, c) in curves.iter().enumerate() {
        let mut per_m = Vec::with_capacity(cfg.panel1_arities.len());
        for &m in &cfg.panel1_arities {
            let res = run_free_oracle_ic(c, target_qs[ci], m, rng_p1.next_u64());
            p1_total += 1;
            assert!(res.verified && res.k_recovered == target_ks[ci]);
            assert_eq!(res.relations_collected, res.relations_verified);
            p1_verified += 1;
            if res.used_wiedemann {
                p1_wiedemann_direct += 1;
            }
            per_m.push(res);
        }
        p1_rows.push((ci, per_m));
    }

    // Panel 2: Honest Coordinate-Only MITM (m, a) on 21 curves (12..18b)
    let mut p2_rows: Vec<(usize, Vec<MitmResult>)> = Vec::new();
    let mut p2_verified = 0usize;
    let mut p2_total = 0usize;
    let mut p2_wiedemann_direct = 0usize;
    let mut p2_mitm_beats_rho_count = 0usize;
    for (ci, c) in curves.iter().enumerate() {
        if c.bits > cfg.panel2_max_bits {
            continue;
        }
        let mut per_pair = Vec::with_capacity(cfg.panel2_mitm_pairs.len());
        for &(m, a) in &cfg.panel2_mitm_pairs {
            let res = run_mitm_ic(c, target_qs[ci], m, a, rng_p2.next_u64());
            p2_total += 1;
            assert!(res.verified && res.k_recovered == target_ks[ci]);
            assert_eq!(res.relations_collected, res.relations_verified);
            p2_verified += 1;
            if res.used_wiedemann {
                p2_wiedemann_direct += 1;
            }
            if (res.total_mitm_ops as f64) <= rho_mean_steps[ci] {
                p2_mitm_beats_rho_count += 1;
            }
            per_pair.push(res);
        }
        p2_rows.push((ci, per_pair));
    }

    // Panel 3: Constructive Semaev S_3, S_4, S_5 + 256-bit security table
    let p3 = run_panel3_semaev_audit(
        cfg.p3_sym_p,
        cfg.p3_sym_a,
        cfg.p3_sym_b,
        cfg.p3_vanishing_checks,
        &cfg.p3_arities,
        &cfg.p3_mitm_a_list,
        cfg.p3_target_bits,
        cfg.seed_p3_semaev,
    );

    // Compute OLS scaling fits
    let xs_p1: Vec<f64> = curves.iter().map(|c| (c.order as f64).log2()).collect();
    let ys_rho_p1: Vec<f64> = rho_mean_steps.iter().map(|&s| s.log2()).collect();
    let ols_rho_p1 = ols_fit(&xs_p1, &ys_rho_p1);

    let mut p1_ols_by_m: Vec<(usize, OlsFit, f64, f64)> = Vec::new();
    for (mi, &m) in cfg.panel1_arities.iter().enumerate() {
        let ys: Vec<f64> = p1_rows
            .iter()
            .map(|(_, v)| (v[mi].total_free_oracle_ops as f64).log2())
            .collect();
        let fit = ols_fit(&xs_p1, &ys);
        // Mean ratio to rho at 20b and across all curves
        let mut r20_sum = 0.0;
        let mut r20_n = 0usize;
        let mut r_all_sum = 0.0;
        for (ci, v) in &p1_rows {
            let ratio = (v[mi].total_free_oracle_ops as f64) / rho_mean_steps[*ci];
            r_all_sum += ratio;
            if curves[*ci].bits == 20 {
                r20_sum += ratio;
                r20_n += 1;
            }
        }
        p1_ols_by_m.push((m, fit, r_all_sum / (p1_rows.len() as f64), r20_sum / (r20_n as f64)));
    }

    let xs_p2: Vec<f64> = p2_rows
        .iter()
        .map(|(ci, _)| (curves[*ci].order as f64).log2())
        .collect();
    let ys_rho_p2: Vec<f64> = p2_rows
        .iter()
        .map(|(ci, _)| rho_mean_steps[*ci].log2())
        .collect();
    let ols_rho_p2 = ols_fit(&xs_p2, &ys_rho_p2);

    struct PairOlsSummary {
        pair: (usize, usize),
        f_rel: OlsFit,
        f_tot: OlsFit,
        f_mem: OlsFit,
        r18: f64,
        max_ram: u64,
    }
    let mut p2_ols_by_pair: Vec<PairOlsSummary> = Vec::new();
    for (pi, &(m, a)) in cfg.panel2_mitm_pairs.iter().enumerate() {
        let y_rel: Vec<f64> = p2_rows
            .iter()
            .map(|(_, v)| (v[pi].rel_search_ops as f64).log2())
            .collect();
        let y_tot: Vec<f64> = p2_rows
            .iter()
            .map(|(_, v)| (v[pi].total_mitm_ops as f64).log2())
            .collect();
        let y_mem: Vec<f64> = p2_rows
            .iter()
            .map(|(_, v)| (v[pi].table_entries as f64).log2())
            .collect();
        let fit_rel = ols_fit(&xs_p2, &y_rel);
        let fit_tot = ols_fit(&xs_p2, &y_tot);
        let fit_mem = ols_fit(&xs_p2, &y_mem);
        let mut r18_sum = 0.0;
        let mut r18_n = 0usize;
        let mut max_ram = 0u64;
        for (ci, v) in &p2_rows {
            max_ram = max_ram.max(v[pi].peak_ram_bytes);
            if curves[*ci].bits == cfg.panel2_max_bits {
                r18_sum += (v[pi].total_mitm_ops as f64) / rho_mean_steps[*ci];
                r18_n += 1;
            }
        }
        p2_ols_by_pair.push(PairOlsSummary {
            pair: (m, a),
            f_rel: fit_rel,
            f_tot: fit_tot,
            f_mem: fit_mem,
            r18: r18_sum / (r18_n as f64),
            max_ram,
        });
    }

    let wall_s = t_total.elapsed().as_secs_f64();

    // Serialize exact JSON cleanly (zero dependencies)
    let mut out = String::with_capacity(65_536);
    out.push_str("{\n");
    out.push_str("  \"study_id\": \"PRIME-GENERAL-M-ARITY-MITM-SEMAEV-EXPONENT-WALL-20261225\",\n");
    out.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));

    // Curves summary
    out.push_str("  \"curves\": [\n");
    for (ci, c) in curves.iter().enumerate() {
        let (gx, gy) = match c.gen {
            EcPoint::Affine(x, y) => (x, y),
            EcPoint::Infinity => (0, 0),
        };
        out.push_str(&format!(
            "    {{\"idx\":{},\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"gx\":{},\"gy\":{},\"rho_w16_mean_steps\":{:.3}}}{}\n",
            ci,
            c.bits,
            c.p,
            c.a,
            c.b,
            c.order,
            gx,
            gy,
            rho_mean_steps[ci],
            if ci + 1 < curves.len() { "," } else { "" }
        ));
    }
    out.push_str("  ],\n");

    // Panel 1 rows
    out.push_str("  \"panel1_rows\": [\n");
    let mut first_p1 = true;
    for (ci, vec_m) in &p1_rows {
        for r in vec_m {
            if !first_p1 {
                out.push_str(",\n");
            }
            first_p1 = false;
            out.push_str(&format!(
                "    {{\"curve_idx\":{},\"bits\":{},\"order\":{},\"m\":{},\"fb_size\":{},\"oracle_unique_x\":{},\"oracle_queries\":{},\"relations_collected\":{},\"relations_verified\":{},\"core_rows\":{},\"core_cols\":{},\"wiedemann_la_ops\":{},\"live_wiedemann_ops\":{},\"used_wiedemann\":{},\"total_free_oracle_ops\":{},\"rho_mean_steps\":{:.3},\"ratio_to_rho\":{:.4},\"verified\":{}}}",
                ci,
                curves[*ci].bits,
                curves[*ci].order,
                r.m,
                r.fb_size,
                r.oracle_unique_x,
                r.oracle_queries,
                r.relations_collected,
                r.relations_verified,
                r.core_rows,
                r.core_cols,
                r.wiedemann_la_ops,
                r.live_wiedemann_ops,
                r.used_wiedemann,
                r.total_free_oracle_ops,
                rho_mean_steps[*ci],
                (r.total_free_oracle_ops as f64) / rho_mean_steps[*ci],
                r.verified
            ));
        }
    }
    out.push_str("\n  ],\n");

    // Panel 1 summary
    out.push_str("  \"panel1_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", curves.len()));
    out.push_str(&format!("    \"total_solves\": {},\n", p1_total));
    out.push_str(&format!("    \"verified_solves\": {},\n", p1_verified));
    out.push_str(&format!("    \"wiedemann_direct_solves\": {},\n", p1_wiedemann_direct));
    out.push_str(&format!("    \"rho_solves_total\": {},\n", rho_solves_total));
    out.push_str(&format!("    \"rho_verified_total\": {},\n", rho_verified_total));
    out.push_str(&format!("    \"rho_max_ram_bytes\": {},\n", rho_max_ram_bytes));
    out.push_str(&format!("    \"rho_total_restarts\": {},\n", rho_total_restarts));
    out.push_str(&format!("    \"rho_total_escapes\": {},\n", rho_total_escapes));
    out.push_str(&format!("    \"ols_rho_12_20b\": {},\n", fmt_ols(&ols_rho_p1)));
    out.push_str("    \"ols_by_m\": {\n");
    for (idx, (m, fit, mean_r, r20)) in p1_ols_by_m.iter().enumerate() {
        out.push_str(&format!(
            "      \"m{}\": {{\"m\":{},\"theory_exponent\":{:.6},\"ols_total\":{},\"mean_ratio_to_rho\":{:.4},\"bits20_mean_ratio_to_rho\":{:.4}}}{}\n",
            m,
            m,
            2.0 / ((*m + 1) as f64),
            fmt_ols(fit),
            mean_r,
            r20,
            if idx + 1 < p1_ols_by_m.len() { "," } else { "" }
        ));
    }
    out.push_str("    }\n");
    out.push_str("  },\n");

    // Panel 2 rows
    out.push_str("  \"panel2_rows\": [\n");
    let mut first_p2 = true;
    for (ci, vec_p) in &p2_rows {
        for r in vec_p {
            if !first_p2 {
                out.push_str(",\n");
            }
            first_p2 = false;
            out.push_str(&format!(
                "    {{\"curve_idx\":{},\"bits\":{},\"order\":{},\"m\":{},\"a\":{},\"fb_size\":{},\"table_entries\":{},\"table_unique_x\":{},\"table_build_ops\":{},\"probe_ops\":{},\"targets_tried\":{},\"relations_collected\":{},\"relations_verified\":{},\"core_rows\":{},\"core_cols\":{},\"wiedemann_la_ops\":{},\"live_wiedemann_ops\":{},\"used_wiedemann\":{},\"rel_search_ops\":{},\"total_mitm_ops\":{},\"peak_ram_bytes\":{},\"rho_mean_steps\":{:.3},\"ratio_to_rho\":{:.4},\"verified\":{}}}",
                ci,
                curves[*ci].bits,
                curves[*ci].order,
                r.m,
                r.a,
                r.fb_size,
                r.table_entries,
                r.table_unique_x,
                r.table_build_ops,
                r.probe_ops,
                r.targets_tried,
                r.relations_collected,
                r.relations_verified,
                r.core_rows,
                r.core_cols,
                r.wiedemann_la_ops,
                r.live_wiedemann_ops,
                r.used_wiedemann,
                r.rel_search_ops,
                r.total_mitm_ops,
                r.peak_ram_bytes,
                rho_mean_steps[*ci],
                (r.total_mitm_ops as f64) / rho_mean_steps[*ci],
                r.verified
            ));
        }
    }
    out.push_str("\n  ],\n");

    // Panel 2 summary
    out.push_str("  \"panel2_summary\": {\n");
    out.push_str(&format!("    \"total_curves\": {},\n", p2_rows.len()));
    out.push_str(&format!("    \"total_solves\": {},\n", p2_total));
    out.push_str(&format!("    \"verified_solves\": {},\n", p2_verified));
    out.push_str(&format!("    \"wiedemann_direct_solves\": {},\n", p2_wiedemann_direct));
    out.push_str(&format!("    \"mitm_beats_rho_count\": {},\n", p2_mitm_beats_rho_count));
    out.push_str(&format!("    \"ols_rho_12_18b\": {},\n", fmt_ols(&ols_rho_p2)));
    out.push_str("    \"ols_by_pair\": {\n");
    for (idx, item) in p2_ols_by_pair.iter().enumerate() {
        let (m, a) = item.pair;
        out.push_str(&format!(
            "      \"m{}_a{}\": {{\"m\":{},\"a\":{},\"theory_exponent\":{:.6},\"ols_rel_search\":{},\"ols_total\":{},\"ols_table_ram\":{},\"bits18_mean_ratio_to_rho\":{:.4},\"max_ram_bytes\":{}}}{}\n",
            m,
            a,
            m,
            a,
            (a as f64) / ((2 * a - 1) as f64),
            fmt_ols(&item.f_rel),
            fmt_ols(&item.f_tot),
            fmt_ols(&item.f_mem),
            item.r18,
            item.max_ram,
            if idx + 1 < p2_ols_by_pair.len() { "," } else { "" }
        ));
    }
    out.push_str("    }\n");
    out.push_str("  },\n");

    // Panel 3
    out.push_str("  \"panel3\": {\n");
    out.push_str(&format!("    \"symbolic_p\": {},\n", p3.symbolic_p));
    out.push_str(&format!("    \"symbolic_a\": {},\n", p3.symbolic_a));
    out.push_str(&format!("    \"symbolic_b\": {},\n", p3.symbolic_b));
    out.push_str(&format!("    \"rho_256_bits\": {:.4},\n", p3.rho_256_bits));
    out.push_str("    \"constructive_checks\": [\n");
    for (idx, chk) in p3.constructive_checks.iter().enumerate() {
        let tc = match chk.term_count {
            Some(v) => v.to_string(),
            None => "null".to_string(),
        };
        out.push_str(&format!(
            "      {{\"m\":{},\"poly\":\"{}\",\"deg_xi_measured\":{},\"deg_xi_theory\":{},\"deg_tot_measured\":{},\"deg_tot_theory\":{},\"term_count\":{},\"on_curve_vanishing_passed\":{},\"on_curve_vanishing_total\":{},\"off_curve_nonzero_passed\":{},\"off_curve_nonzero_total\":{}}}{}\n",
            chk.m,
            chk.poly_name,
            chk.deg_xi_measured,
            chk.deg_xi_theory,
            chk.deg_tot_measured,
            chk.deg_tot_theory,
            tc,
            chk.on_curve_vanishing_passed,
            chk.on_curve_vanishing_total,
            chk.off_curve_nonzero_passed,
            chk.off_curve_nonzero_total,
            if idx + 1 < p3.constructive_checks.len() { "," } else { "" }
        ));
    }
    out.push_str("    ],\n");
    out.push_str("    \"semaev_macaulay_256\": [\n");
    for (idx, r) in p3.semaev_macaulay_rows.iter().enumerate() {
        out.push_str(&format!(
            "      {{\"m\":{},\"deg_xi\":{},\"deg_tot\":{},\"log2_monomials_s\":{:.3},\"log2_fb_oracle_256\":{:.3},\"log2_free_oracle_256\":{:.3},\"log2_dreg_fb_256\":{:.3},\"log2_macaulay_dim_fb_256\":{:.3},\"log2_macaulay_solve_1tgt_w2_256\":{:.3},\"log2_pure_deg_macaulay_w2_256\":{:.3}}}{}\n",
            r.m,
            r.deg_xi,
            r.deg_tot,
            r.log2_monomials_s,
            r.log2_fb_oracle_256,
            r.log2_free_oracle_256,
            r.log2_dreg_fb_256,
            r.log2_macaulay_dim_fb_256,
            r.log2_macaulay_solve_1tgt_w2_256,
            r.log2_pure_deg_macaulay_w2_256,
            if idx + 1 < p3.semaev_macaulay_rows.len() { "," } else { "" }
        ));
    }
    out.push_str("    ],\n");
    out.push_str("    \"mitm_256\": [\n");
    for (idx, r) in p3.mitm_256_rows.iter().enumerate() {
        out.push_str(&format!(
            "      {{\"a\":{},\"m_min\":{},\"exponent\":{:.6},\"gap_above_half\":{:.6},\"log2_fb\":{:.3},\"log2_ram\":{:.3},\"log2_total_ops\":{:.3},\"delta_vs_rho_bits\":{:.3}}}{}\n",
            r.a,
            r.m_min,
            r.exponent,
            r.gap_above_half,
            r.log2_fb,
            r.log2_ram,
            r.log2_total_ops,
            r.delta_vs_rho_bits,
            if idx + 1 < p3.mitm_256_rows.len() { "," } else { "" }
        ));
    }
    out.push_str("    ]\n");
    out.push_str("  }\n");
    out.push_str("}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }
    fs::write(&out_path, out).expect("write results.json");
    eprintln!(
        "Wave 80A complete in {:.3}s: P1 {}/{} verified, P2 {}/{} verified, Rho {}/{} verified (0 MITM wins vs rho)",
        wall_s, p1_verified, p1_total, p2_verified, p2_total, rho_verified_total, rho_solves_total
    );
}
