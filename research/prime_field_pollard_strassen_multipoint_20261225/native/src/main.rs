#![forbid(unsafe_code)]

//! CLI runner for Wave 78B (`PRIME-POLLARD-STRASSEN-MULTIPOINT-ZERODIVISOR-20261225`).
//! Reads immutable `SEEDS.json` and emits exact, deterministic JSON results.

use prime_ps_multipoint::{
    factor_pollard_strassen_with_plans, factor_trial_division_odd, generate_balanced_semiprime,
    generate_cold_prime_curve, ols_log2, probe_composite_rigidity, probe_fp_rigidity,
    solve_hash_bsgs, solve_horner_poly_bsgs, solve_multipoint_subproduct_bsgs, solve_rho_neg_w16,
    OpCounter, PolyEngine, RigidityStats, SemiprimeSpec, SplitMix64, SubproductTree,
};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn parse_f64_field(json: &str, key: &str) -> f64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(after.len());
    after[..end].parse::<f64>().unwrap()
}

fn parse_u32_array(json: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let rest = &json[pos + needle.len()..];
    let open = rest.find('[').unwrap();
    let close = rest[open..].find(']').unwrap();
    let inside = &rest[open + 1..open + close];
    inside
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().unwrap())
            }
        })
        .collect()
}

fn parse_usize_array(json: &str, key: &str) -> Vec<usize> {
    parse_u32_array(json, key)
        .into_iter()
        .map(|v| v as usize)
        .collect()
}

fn fmt_ols(fit: prime_ps_multipoint::OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}, \"r2\": {:.6}, \"n\": {}}}",
        fit.slope, fit.intercept, fit.ci95_lo, fit.ci95_hi, fit.r2, fit.n
    )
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
            other => panic!("unexpected argument: {other}"),
        }
    }
    assert!(!seeds_path.is_empty() && !out_path.is_empty(), "usage: --seeds <path> --out <path>");

    let t_total = Instant::now();
    let seeds_txt = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let s_p1a = parse_u64_field(&seeds_txt, "panel1a_fme_bench");
    let s_p1b = parse_u64_field(&seeds_txt, "panel1b_semiprime_gen");
    let s_p2a_fp = parse_u64_field(&seeds_txt, "panel2a_rigidity_fp");
    let s_p2a_comp = parse_u64_field(&seeds_txt, "panel2a_rigidity_composite");
    let s_p2b_curve = parse_u64_field(&seeds_txt, "panel2b_curve_gen");
    let s_p2b_q = parse_u64_field(&seeds_txt, "panel2b_target_q");
    let s_p2b_rho_t = parse_u64_field(&seeds_txt, "panel2b_rho_targets");
    let s_p2b_rho_w = parse_u64_field(&seeds_txt, "panel2b_rho_walks");

    let fme_sizes = parse_usize_array(&seeds_txt, "panel1a_fme_sizes");
    let p_ntt = parse_u64_field(&seeds_txt, "p_ntt");
    let p_gen = parse_u64_field(&seeds_txt, "p_gen");
    let core_sp_bits = parse_u32_array(&seeds_txt, "panel1b_core_semiprime_bits");
    let ext_sp_bits = parse_u32_array(&seeds_txt, "panel1b_ext_semiprime_bits");
    let min_ratio = parse_f64_field(&seeds_txt, "min_p_ratio_sqrt_m");
    let max_ratio = parse_f64_field(&seeds_txt, "max_p_ratio_sqrt_m");
    let kar_thresh = parse_u64_field(&seeds_txt, "karatsuba_threshold") as usize;
    let ntt_thresh = parse_u64_field(&seeds_txt, "ntt_threshold") as usize;
    let rep_small = parse_u64_field(&seeds_txt, "timing_repeats_small") as usize;
    let rep_large = parse_u64_field(&seeds_txt, "timing_repeats_large") as usize;

    let batches_per_curve = parse_u64_field(&seeds_txt, "batches_per_curve") as usize;
    let batches_per_sp = parse_u64_field(&seeds_txt, "batches_per_semiprime") as usize;
    let batch_sizes = parse_usize_array(&seeds_txt, "batch_sizes");
    let curve_bits = parse_u32_array(&seeds_txt, "panel2b_curve_bits");
    let rho_targets_per_curve = parse_u64_field(&seeds_txt, "rho_targets_per_curve") as usize;
    let fme_leaf_thresh = parse_u64_field(&seeds_txt, "fme_leaf_threshold") as usize;

    // ========================================================================
    // Panel 1A: Exact Multipoint Evaluation Parity & Speedup over F_p
    // ========================================================================
    let mut rng_1a = SplitMix64::new(s_p1a);
    let mut p1a_rows = Vec::new();
    let mut p1a_parity_total = 0usize;
    let mut p1a_parity_exact = 0usize;
    let mut p1a_xs = Vec::new();
    let mut p1a_horner_fmuls = Vec::new();
    let mut p1a_kar_fmuls = Vec::new();
    let mut p1a_ntt_fmuls = Vec::new();
    let mut p1a_speedup_256 = 0.0f64;
    let mut p1a_speedup_512 = 0.0f64;
    let mut p1a_speedup_1024 = 0.0f64;

    for &m_sz in &fme_sizes {
        let poly_ntt: Vec<u64> = (0..m_sz).map(|_| rng_1a.gen_range(p_ntt)).collect();
        let pts_ntt: Vec<u64> = (0..m_sz).map(|_| rng_1a.gen_range(p_ntt)).collect();

        // Direct Horner over p_ntt
        let eng_h = PolyEngine::new(p_ntt, false, kar_thresh, ntt_thresh);
        let mut c_h = OpCounter::default();
        let t_h = Instant::now();
        let res_h = eng_h.eval_horner_many(&poly_ntt, &pts_ntt, &mut c_h);
        let ns_h = t_h.elapsed().as_nanos() as u64;

        // Pure Karatsuba BLS FME over p_ntt
        let mut eng_k = PolyEngine::new(p_ntt, false, kar_thresh, ntt_thresh);
        let mut c_k = OpCounter::default();
        let t_k = Instant::now();
        let tree_k = SubproductTree::build(&mut eng_k, &pts_ntt, &mut c_k);
        let res_k = tree_k.eval_bls_transposed(&poly_ntt, &mut eng_k, 8, &mut c_k);
        let ns_k = t_k.elapsed().as_nanos() as u64;

        // Hybrid Karatsuba + NTT BLS FME over p_ntt (also cross-checked vs remainder tree!)
        let mut eng_n = PolyEngine::new(p_ntt, true, kar_thresh, ntt_thresh);
        let mut c_n_tree = OpCounter::default();
        let t_n = Instant::now();
        let tree_n = SubproductTree::build(&mut eng_n, &pts_ntt, &mut c_n_tree);
        let mut c_n_eval = OpCounter::default();
        let t_n_eval = Instant::now();
        let res_n = tree_n.eval_bls_transposed(&poly_ntt, &mut eng_n, 8, &mut c_n_eval);
        let ns_n_eval = t_n_eval.elapsed().as_nanos() as u64;
        let ns_n = t_n.elapsed().as_nanos() as u64;
        let total_n_fmul = c_n_tree.ring_muls + c_n_eval.ring_muls;

        let mut c_rem_chk = OpCounter::default();
        let res_rem = tree_n.eval_remainder_tree(&poly_ntt, &mut eng_n, 16, &mut c_rem_chk);

        // Generic non-NTT prime p_gen parity check (Karatsuba + 2-prime CRT NTT)
        let poly_gen: Vec<u64> = (0..m_sz).map(|_| rng_1a.gen_range(p_gen)).collect();
        let pts_gen: Vec<u64> = (0..m_sz).map(|_| rng_1a.gen_range(p_gen)).collect();
        let mut eng_g = PolyEngine::new(p_gen, true, kar_thresh, ntt_thresh);
        let mut c_gh = OpCounter::default();
        let mut c_gn = OpCounter::default();
        let res_gh = eng_g.eval_horner_many(&poly_gen, &pts_gen, &mut c_gh);
        let tree_g = SubproductTree::build(&mut eng_g, &pts_gen, &mut c_gn);
        let res_gn = tree_g.eval_bls_transposed(&poly_gen, &mut eng_g, 8, &mut c_gn);

        let exact_ntt = res_h == res_k && res_h == res_n && res_h == res_rem;
        let exact_gen = res_gh == res_gn;
        p1a_parity_total += 2;
        if exact_ntt {
            p1a_parity_exact += 1;
        }
        if exact_gen {
            p1a_parity_exact += 1;
        }

        let speedup_fmul = (c_h.ring_muls as f64) / (total_n_fmul.max(1) as f64);
        let speedup_eval_fmul = (c_h.ring_muls as f64) / (c_n_eval.ring_muls.max(1) as f64);
        let speedup_wall = (ns_h as f64) / (ns_n.max(1) as f64);
        let speedup_eval_wall = (ns_h as f64) / (ns_n_eval.max(1) as f64);
        if m_sz == 256 {
            p1a_speedup_256 = speedup_eval_fmul;
        }
        if m_sz == 512 {
            p1a_speedup_512 = speedup_eval_fmul;
        }
        if m_sz == 1024 {
            p1a_speedup_1024 = speedup_eval_fmul;
        }
        p1a_xs.push(m_sz as f64);
        p1a_horner_fmuls.push(c_h.ring_muls as f64);
        p1a_kar_fmuls.push(c_k.ring_muls as f64);
        p1a_ntt_fmuls.push(total_n_fmul as f64);

        p1a_rows.push(format!(
            "{{\"m\": {}, \"exact_parity_ntt\": {}, \"exact_parity_gen\": {}, \"horner_fmul\": {}, \"karatsuba_fme_fmul\": {}, \"hybrid_ntt_fme_fmul\": {}, \"hybrid_ntt_eval_only_fmul\": {}, \"horner_ns\": {}, \"karatsuba_fme_ns\": {}, \"hybrid_ntt_fme_ns\": {}, \"hybrid_ntt_eval_only_ns\": {}, \"speedup_total_fmul\": {:.4}, \"speedup_eval_fmul\": {:.4}, \"speedup_wall\": {:.4}, \"speedup_eval_wall\": {:.4}}}",
            m_sz, exact_ntt, exact_gen, c_h.ring_muls, c_k.ring_muls, total_n_fmul, c_n_eval.ring_muls, ns_h, ns_k, ns_n, ns_n_eval, speedup_fmul, speedup_eval_fmul, speedup_wall, speedup_eval_wall
        ));
    }

    let p1a_ols_horner = ols_log2(&p1a_xs, &p1a_horner_fmuls);
    let p1a_ols_kar = ols_log2(&p1a_xs, &p1a_kar_fmuls);
    let p1a_ols_ntt = ols_log2(&p1a_xs, &p1a_ntt_fmuls);

    // ========================================================================
    // Panel 1B: Live Pollard-Strassen Factoring vs Odd Trial Division
    // ========================================================================
    let mut rng_1b = SplitMix64::new(s_p1b);
    let mut all_sp_bits = core_sp_bits.clone();
    all_sp_bits.extend_from_slice(&ext_sp_bits);
    let core_len = core_sp_bits.len();

    let mut semiprimes: Vec<SemiprimeSpec> = Vec::with_capacity(all_sp_bits.len());
    let mut p1b_rows = Vec::new();
    let mut p1b_verified = 0usize;

    let mut core_ms = Vec::new();
    let mut core_ps_ops = Vec::new();
    let mut core_td_ops = Vec::new();
    let mut core_ps_ns = Vec::new();
    let mut core_td_ns = Vec::new();

    let mut full_ms = Vec::new();
    let mut full_ps_ops = Vec::new();
    let mut full_td_ops = Vec::new();
    let mut full_ps_ns = Vec::new();
    let mut full_td_ns = Vec::new();

    let mut asym_ms = Vec::new();
    let mut asym_ps_ops = Vec::new();
    let mut asym_td_ops = Vec::new();
    let mut asym_ps_ns = Vec::new();
    let mut asym_td_ns = Vec::new();

    let mut u28_ms = Vec::new();
    let mut u28_ps_ops = Vec::new();
    let mut u28_td_ops = Vec::new();

    let mut first_ops_win_bits: Option<u32> = None;
    let mut first_wall_win_bits: Option<u32> = None;
    let mut max_ops_speedup = 0.0f64;
    let mut max_wall_speedup = 0.0f64;

    let (shared_p1, shared_p2) = PolyEngine::shared_crt_plans(14);
    for (idx, &bits) in all_sp_bits.iter().enumerate() {
        let sp = generate_balanced_semiprime(bits, min_ratio, max_ratio, &mut rng_1b);
        let reps = if bits <= 36 { rep_small } else { rep_large };
        let mut best_td = factor_trial_division_odd(sp.m);
        let mut best_ps = factor_pollard_strassen_with_plans(sp.m, kar_thresh, ntt_thresh, &shared_p1, &shared_p2);
        for _ in 1..reps {
            let td = factor_trial_division_odd(sp.m);
            if td.wall_ns < best_td.wall_ns {
                best_td = td;
            }
            let ps = factor_pollard_strassen_with_plans(sp.m, kar_thresh, ntt_thresh, &shared_p1, &shared_p2);
            if ps.wall_ns < best_ps.wall_ns {
                best_ps = ps;
            }
        }
        assert!(best_td.verified && best_ps.verified && best_ps.p_rec == sp.p && best_ps.q_rec == sp.q);
        p1b_verified += 1;

        let ops_speedup = (best_td.ops as f64) / (best_ps.ops.max(1) as f64);
        let wall_speedup = (best_td.wall_ns as f64) / (best_ps.wall_ns.max(1) as f64);
        if ops_speedup > 1.0 && first_ops_win_bits.is_none() {
            first_ops_win_bits = Some(bits);
        }
        if wall_speedup > 1.0 && first_wall_win_bits.is_none() {
            first_wall_win_bits = Some(bits);
        }
        if ops_speedup > max_ops_speedup {
            max_ops_speedup = ops_speedup;
        }
        if wall_speedup > max_wall_speedup {
            max_wall_speedup = wall_speedup;
        }

        if idx < core_len {
            core_ms.push(sp.m as f64);
            core_ps_ops.push(best_ps.ops as f64);
            core_td_ops.push(best_td.ops as f64);
            core_ps_ns.push(best_ps.wall_ns.max(1) as f64);
            core_td_ns.push(best_td.wall_ns.max(1) as f64);
        }
        full_ms.push(sp.m as f64);
        full_ps_ops.push(best_ps.ops as f64);
        full_td_ops.push(best_td.ops as f64);
        full_ps_ns.push(best_ps.wall_ns.max(1) as f64);
        full_td_ns.push(best_td.wall_ns.max(1) as f64);
        if bits >= 24 {
            asym_ms.push(sp.m as f64);
            asym_ps_ops.push(best_ps.ops as f64);
            asym_td_ops.push(best_td.ops as f64);
            asym_ps_ns.push(best_ps.wall_ns.max(1) as f64);
            asym_td_ns.push(best_td.wall_ns.max(1) as f64);
        }
        if bits >= 28 {
            u28_ms.push(sp.m as f64);
            u28_ps_ops.push(best_ps.ops as f64);
            u28_td_ops.push(best_td.ops as f64);
        }

        p1b_rows.push(format!(
            "{{\"idx\": {}, \"tier\": \"{}\", \"bits\": {}, \"m\": {}, \"p\": {}, \"q\": {}, \"b_param\": {}, \"l_param\": {}, \"ps_ops\": {}, \"td_ops\": {}, \"ops_speedup_td_over_ps\": {:.4}, \"ps_ns\": {}, \"td_ns\": {}, \"wall_speedup_td_over_ps\": {:.4}, \"winning_gcd\": {}, \"verified\": {}}}",
            idx,
            if idx < core_len { "core_16_32b" } else { "ext_36_48b" },
            bits,
            sp.m,
            sp.p,
            sp.q,
            best_ps.b_param,
            best_ps.l_param,
            best_ps.ops,
            best_td.ops,
            ops_speedup,
            best_ps.wall_ns,
            best_td.wall_ns,
            wall_speedup,
            best_ps.winning_gcd,
            best_ps.verified && best_td.verified
        ));
        semiprimes.push(sp);
    }

    let p1b_core_ps_ops_ols = ols_log2(&core_ms, &core_ps_ops);
    let p1b_core_td_ops_ols = ols_log2(&core_ms, &core_td_ops);
    let p1b_full_ps_ops_ols = ols_log2(&full_ms, &full_ps_ops);
    let p1b_full_td_ops_ols = ols_log2(&full_ms, &full_td_ops);
    let p1b_full_ps_wall_ols = ols_log2(&full_ms, &full_ps_ns);
    let p1b_full_td_wall_ols = ols_log2(&full_ms, &full_td_ns);
    let p1b_asym_ps_ops_ols = ols_log2(&asym_ms, &asym_ps_ops);
    let p1b_asym_td_ops_ols = ols_log2(&asym_ms, &asym_td_ops);
    let p1b_asym_ps_wall_ols = ols_log2(&asym_ms, &asym_ps_ns);
    let p1b_asym_td_wall_ols = ols_log2(&asym_ms, &asym_td_ns);
    let p1b_u28_ps_ops_ols = ols_log2(&u28_ms, &u28_ps_ops);
    let p1b_u28_td_ops_ols = ols_log2(&u28_ms, &u28_td_ops);

    // ========================================================================
    // Panel 2: Generate 32 Cold Generic Prime-Order E(F_p) Curves (12b..18b)
    // ========================================================================
    let mut rng_curve = SplitMix64::new(s_p2b_curve);
    let curves: Vec<_> = curve_bits
        .iter()
        .map(|&b| generate_cold_prime_curve(b, &mut rng_curve))
        .collect();

    // ========================================================================
    // Panel 2A: Integral-Domain Zero-Divisor Rigidity Probe
    // ========================================================================
    let mut rng_rig_fp = SplitMix64::new(s_p2a_fp);
    let mut fp_rig_agg = RigidityStats::default();
    for c in &curves {
        let s = probe_fp_rigidity(c, batches_per_curve, &batch_sizes, &mut rng_rig_fp);
        fp_rig_agg.total_batches += s.total_batches;
        fp_rig_agg.gcd_eq_1 += s.gcd_eq_1;
        fp_rig_agg.gcd_eq_modulus += s.gcd_eq_modulus;
        fp_rig_agg.gcd_nontrivial += s.gcd_nontrivial;
    }

    let mut rng_rig_comp = SplitMix64::new(s_p2a_comp);
    let mut comp_rig_agg = RigidityStats::default();
    for sp in &semiprimes {
        let s = probe_composite_rigidity(sp, batches_per_sp, &batch_sizes, &mut rng_rig_comp);
        comp_rig_agg.total_batches += s.total_batches;
        comp_rig_agg.gcd_eq_1 += s.gcd_eq_1;
        comp_rig_agg.gcd_eq_modulus += s.gcd_eq_modulus;
        comp_rig_agg.gcd_nontrivial += s.gcd_nontrivial;
        comp_rig_agg.nonzero_mod_m_with_factor += s.nonzero_mod_m_with_factor;
    }

    // ========================================================================
    // Panel 2B: Live End-to-End ECDLP Benchmarks Across 32 Curves (12b..18b)
    // ========================================================================
    let mut rng_q = SplitMix64::new(s_p2b_q);
    let mut rng_rho_t = SplitMix64::new(s_p2b_rho_t);
    let mut rng_rho_w = SplitMix64::new(s_p2b_rho_w);

    let mut p2b_rows = Vec::new();
    let mut total_matched_solves = 0usize;
    let mut total_matched_verified = 0usize;
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut fme_slower_than_hash_and_rho = 0usize;
    let mut fme_faster_than_horner = 0usize;
    let mut max_rho_ram = 0usize;

    let mut ns_vec = Vec::new();
    let mut rho_fmuls = Vec::new();
    let mut hash_fmuls = Vec::new();
    let mut fme_fmuls = Vec::new();
    let mut horner_fmuls = Vec::new();
    let mut rho_walls = Vec::new();
    let mut hash_walls = Vec::new();
    let mut fme_walls = Vec::new();
    let mut horner_walls = Vec::new();

    // Accumulators for 18b summary
    let mut b18_count = 0usize;
    let mut b18_rho_fmul = 0.0f64;
    let mut b18_hash_fmul = 0.0f64;
    let mut b18_fme_fmul = 0.0f64;
    let mut b18_horner_fmul = 0.0f64;
    let mut b18_rho_ns = 0.0f64;
    let mut b18_hash_ns = 0.0f64;
    let mut b18_fme_ns = 0.0f64;
    let mut b18_horner_ns = 0.0f64;
    let mut b18_rho_ram = 0.0f64;
    let mut b18_hash_ram = 0.0f64;
    let mut b18_fme_ram = 0.0f64;
    let mut b18_horner_ram = 0.0f64;

    for (idx, curve) in curves.iter().enumerate() {
        let k_main = 1 + rng_q.gen_range(curve.n - 1);
        let q_main = curve.scalar_mul(curve.g, k_main);

        let r_hash = solve_hash_bsgs(curve, q_main, k_main);
        let r_fme = solve_multipoint_subproduct_bsgs(curve, q_main, k_main, kar_thresh, ntt_thresh, fme_leaf_thresh);
        let r_horner = solve_horner_poly_bsgs(curve, q_main, k_main);

        // Run rho_neg_w16 on k_main + (rho_targets_per_curve - 1) additional targets
        let r_rho_main = solve_rho_neg_w16(curve, q_main, k_main, &mut rng_rho_w);
        assert!(r_hash.verified && r_fme.verified && r_horner.verified && r_rho_main.verified);

        let mut rho_fmul_sum = r_rho_main.fmul as f64;
        let mut rho_ns_sum = r_rho_main.wall_ns as f64;
        let mut rho_ram_max = r_rho_main.peak_bytes;
        total_rho_solves += 1;
        total_rho_verified += usize::from(r_rho_main.verified);

        for _ in 1..rho_targets_per_curve {
            let kt = 1 + rng_rho_t.gen_range(curve.n - 1);
            let qt = curve.scalar_mul(curve.g, kt);
            let rr = solve_rho_neg_w16(curve, qt, kt, &mut rng_rho_w);
            assert!(rr.verified);
            rho_fmul_sum += rr.fmul as f64;
            rho_ns_sum += rr.wall_ns as f64;
            rho_ram_max = rho_ram_max.max(rr.peak_bytes);
            total_rho_solves += 1;
            total_rho_verified += usize::from(rr.verified);
        }
        let rho_fmul_mean = rho_fmul_sum / (rho_targets_per_curve as f64);
        let rho_ns_mean = rho_ns_sum / (rho_targets_per_curve as f64);
        max_rho_ram = max_rho_ram.max(rho_ram_max);

        total_matched_solves += 4;
        total_matched_verified += usize::from(r_hash.verified)
            + usize::from(r_fme.verified)
            + usize::from(r_horner.verified)
            + usize::from(r_rho_main.verified);

        if (r_fme.fmul as f64) > (r_hash.fmul as f64) && (r_fme.fmul as f64) > rho_fmul_mean {
            fme_slower_than_hash_and_rho += 1;
        }
        if r_fme.fmul < r_horner.fmul {
            fme_faster_than_horner += 1;
        }

        ns_vec.push(curve.n as f64);
        rho_fmuls.push(rho_fmul_mean);
        hash_fmuls.push(r_hash.fmul as f64);
        fme_fmuls.push(r_fme.fmul as f64);
        horner_fmuls.push(r_horner.fmul as f64);
        rho_walls.push(rho_ns_mean.max(1.0));
        hash_walls.push(r_hash.wall_ns.max(1) as f64);
        fme_walls.push(r_fme.wall_ns.max(1) as f64);
        horner_walls.push(r_horner.wall_ns.max(1) as f64);

        if curve.bits == 18 {
            b18_count += 1;
            b18_rho_fmul += rho_fmul_mean;
            b18_hash_fmul += r_hash.fmul as f64;
            b18_fme_fmul += r_fme.fmul as f64;
            b18_horner_fmul += r_horner.fmul as f64;
            b18_rho_ns += rho_ns_mean;
            b18_hash_ns += r_hash.wall_ns as f64;
            b18_fme_ns += r_fme.wall_ns as f64;
            b18_horner_ns += r_horner.wall_ns as f64;
            b18_rho_ram += rho_ram_max as f64;
            b18_hash_ram += r_hash.peak_bytes as f64;
            b18_fme_ram += r_fme.peak_bytes as f64;
            b18_horner_ram += r_horner.peak_bytes as f64;
        }

        p2b_rows.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"m_bsgs\": {}, \"k_main\": {}, \"rho_fmul_mean\": {:.2}, \"hash_fmul\": {}, \"fme_fmul\": {}, \"horner_fmul\": {}, \"rho_ns_mean\": {:.1}, \"hash_ns\": {}, \"fme_ns\": {}, \"horner_ns\": {}, \"rho_ram_bytes\": {}, \"hash_ram_bytes\": {}, \"fme_ram_bytes\": {}, \"horner_ram_bytes\": {}, \"fme_over_hash_fmul\": {:.4}, \"horner_over_fme_fmul\": {:.4}, \"fme_over_hash_ram\": {:.4}}}",
            idx,
            curve.bits,
            curve.p,
            curve.a,
            curve.b,
            curve.n,
            r_hash.m_param,
            k_main,
            rho_fmul_mean,
            r_hash.fmul,
            r_fme.fmul,
            r_horner.fmul,
            rho_ns_mean,
            r_hash.wall_ns,
            r_fme.wall_ns,
            r_horner.wall_ns,
            rho_ram_max,
            r_hash.peak_bytes,
            r_fme.peak_bytes,
            r_horner.peak_bytes,
            (r_fme.fmul as f64) / (r_hash.fmul.max(1) as f64),
            (r_horner.fmul as f64) / (r_fme.fmul.max(1) as f64),
            (r_fme.peak_bytes as f64) / (r_hash.peak_bytes.max(1) as f64)
        ));
    }

    let ols_rho_fmul = ols_log2(&ns_vec, &rho_fmuls);
    let ols_hash_fmul = ols_log2(&ns_vec, &hash_fmuls);
    let ols_fme_fmul = ols_log2(&ns_vec, &fme_fmuls);
    let ols_horner_fmul = ols_log2(&ns_vec, &horner_fmuls);
    let ols_rho_wall = ols_log2(&ns_vec, &rho_walls);
    let ols_hash_wall = ols_log2(&ns_vec, &hash_walls);
    let ols_fme_wall = ols_log2(&ns_vec, &fme_walls);
    let ols_horner_wall = ols_log2(&ns_vec, &horner_walls);

    let c18 = b18_count.max(1) as f64;
    let m18_rho_fmul = b18_rho_fmul / c18;
    let m18_hash_fmul = b18_hash_fmul / c18;
    let m18_fme_fmul = b18_fme_fmul / c18;
    let m18_horner_fmul = b18_horner_fmul / c18;
    let m18_rho_ns = b18_rho_ns / c18;
    let m18_hash_ns = b18_hash_ns / c18;
    let m18_fme_ns = b18_fme_ns / c18;
    let m18_horner_ns = b18_horner_ns / c18;
    let m18_rho_ram = b18_rho_ram / c18;
    let m18_hash_ram = b18_hash_ram / c18;
    let m18_fme_ram = b18_fme_ram / c18;
    let m18_horner_ram = b18_horner_ram / c18;

    let total_wall_s = t_total.elapsed().as_secs_f64();

    let json_out = format!(
        r#"{{
  "study_id": "PRIME-POLLARD-STRASSEN-MULTIPOINT-ZERODIVISOR-20261225",
  "total_wall_s": {total_wall_s:.4},
  "panel1a_summary": {{
    "total_parity_checks": {p1a_parity_total},
    "exact_parity_checks": {p1a_parity_exact},
    "speedup_fmul_m256": {p1a_speedup_256:.4},
    "speedup_fmul_m512": {p1a_speedup_512:.4},
    "speedup_fmul_m1024": {p1a_speedup_1024:.4},
    "ols_horner_fmul": {p1a_ols_horner},
    "ols_karatsuba_fme_fmul": {p1a_ols_kar},
    "ols_hybrid_ntt_fme_fmul": {p1a_ols_ntt}
  }},
  "panel1a_rows": [
    {p1a_rows_str}
  ],
  "panel1b_summary": {{
    "total_semiprimes": {total_sp},
    "core_semiprimes": {core_len},
    "verified_factors": {p1b_verified},
    "core_ps_ops_ols": {core_ps_ols},
    "core_td_ops_ols": {core_td_ols},
    "full_ps_ops_ols": {full_ps_ols},
    "full_td_ops_ols": {full_td_ols},
    "full_ps_wall_ols": {full_ps_wall_ols},
    "full_td_wall_ols": {full_td_wall_ols},
    "asym_24_48b_ps_ops_ols": {asym_ps_ops_ols},
    "asym_24_48b_td_ops_ols": {asym_td_ops_ols},
    "asym_24_48b_ps_wall_ols": {asym_ps_wall_ols},
    "asym_24_48b_td_wall_ols": {asym_td_wall_ols},
    "uniform_28_48b_ps_ops_ols": {u28_ps_ops_ols},
    "uniform_28_48b_td_ops_ols": {u28_td_ops_ols},
    "first_ops_win_bits": {first_ops_win},
    "first_wall_win_bits": {first_wall_win},
    "max_ops_speedup_td_over_ps": {max_ops_speedup:.4},
    "max_wall_speedup_td_over_ps": {max_wall_speedup:.4}
  }},
  "panel1b_rows": [
    {p1b_rows_str}
  ],
  "panel2a_summary": {{
    "fp_total_batches": {fp_tot},
    "fp_gcd_eq_1": {fp_g1},
    "fp_gcd_eq_p": {fp_gp},
    "fp_gcd_nontrivial_leaks": {fp_leak},
    "fp_binary_rigidity_pct": {fp_pct:.4},
    "composite_total_batches": {comp_tot},
    "composite_gcd_nontrivial_extracted": {comp_nt},
    "composite_nonzero_mod_m_exact_p": {comp_nz},
    "composite_extraction_pct": {comp_pct:.4}
  }},
  "panel2b_summary": {{
    "total_curves": {total_curves},
    "total_matched_solves": {total_matched_solves},
    "total_matched_verified": {total_matched_verified},
    "total_rho_solves": {total_rho_solves},
    "total_rho_verified": {total_rho_verified},
    "fme_slower_than_hash_and_rho_curves": {fme_slower_than_hash_and_rho},
    "fme_faster_than_horner_curves": {fme_faster_than_horner},
    "max_rho_ram_bytes": {max_rho_ram},
    "ols_fmul": {{
      "rho_neg_w16": {ols_rho_f},
      "hash_bsgs": {ols_hash_f},
      "multipoint_subproduct_bsgs": {ols_fme_f},
      "horner_poly_bsgs": {ols_horner_f}
    }},
    "ols_wall": {{
      "rho_neg_w16": {ols_rho_w},
      "hash_bsgs": {ols_hash_w},
      "multipoint_subproduct_bsgs": {ols_fme_w},
      "horner_poly_bsgs": {ols_horner_w}
    }},
    "bits_18_means": {{
      "rho_fmul": {m18_rho_fmul:.2},
      "hash_fmul": {m18_hash_fmul:.2},
      "fme_fmul": {m18_fme_fmul:.2},
      "horner_fmul": {m18_horner_fmul:.2},
      "fme_over_hash_fmul": {r18_fme_hash_fmul:.4},
      "horner_over_fme_fmul": {r18_horner_fme_fmul:.4},
      "rho_ns": {m18_rho_ns:.1},
      "hash_ns": {m18_hash_ns:.1},
      "fme_ns": {m18_fme_ns:.1},
      "horner_ns": {m18_horner_ns:.1},
      "rho_ram_bytes": {m18_rho_ram:.1},
      "hash_ram_bytes": {m18_hash_ram:.1},
      "fme_ram_bytes": {m18_fme_ram:.1},
      "horner_ram_bytes": {m18_horner_ram:.1},
      "fme_over_hash_ram": {r18_fme_hash_ram:.4}
    }}
  }},
  "panel2b_rows": [
    {p2b_rows_str}
  ]
}}
"#,
        p1a_ols_horner = fmt_ols(p1a_ols_horner),
        p1a_ols_kar = fmt_ols(p1a_ols_kar),
        p1a_ols_ntt = fmt_ols(p1a_ols_ntt),
        p1a_rows_str = p1a_rows.join(",\n    "),
        total_sp = semiprimes.len(),
        core_ps_ols = fmt_ols(p1b_core_ps_ops_ols),
        core_td_ols = fmt_ols(p1b_core_td_ops_ols),
        full_ps_ols = fmt_ols(p1b_full_ps_ops_ols),
        full_td_ols = fmt_ols(p1b_full_td_ops_ols),
        full_ps_wall_ols = fmt_ols(p1b_full_ps_wall_ols),
        full_td_wall_ols = fmt_ols(p1b_full_td_wall_ols),
        asym_ps_ops_ols = fmt_ols(p1b_asym_ps_ops_ols),
        asym_td_ops_ols = fmt_ols(p1b_asym_td_ops_ols),
        asym_ps_wall_ols = fmt_ols(p1b_asym_ps_wall_ols),
        asym_td_wall_ols = fmt_ols(p1b_asym_td_wall_ols),
        u28_ps_ops_ols = fmt_ols(p1b_u28_ps_ops_ols),
        u28_td_ops_ols = fmt_ols(p1b_u28_td_ops_ols),
        first_ops_win = first_ops_win_bits.map_or("null".to_string(), |b| b.to_string()),
        first_wall_win = first_wall_win_bits.map_or("null".to_string(), |b| b.to_string()),
        p1b_rows_str = p1b_rows.join(",\n    "),
        fp_tot = fp_rig_agg.total_batches,
        fp_g1 = fp_rig_agg.gcd_eq_1,
        fp_gp = fp_rig_agg.gcd_eq_modulus,
        fp_leak = fp_rig_agg.gcd_nontrivial,
        fp_pct = 100.0 * ((fp_rig_agg.gcd_eq_1 + fp_rig_agg.gcd_eq_modulus) as f64)
            / (fp_rig_agg.total_batches.max(1) as f64),
        comp_tot = comp_rig_agg.total_batches,
        comp_nt = comp_rig_agg.gcd_nontrivial,
        comp_nz = comp_rig_agg.nonzero_mod_m_with_factor,
        comp_pct = 100.0 * (comp_rig_agg.nonzero_mod_m_with_factor as f64)
            / (comp_rig_agg.total_batches.max(1) as f64),
        total_curves = curves.len(),
        ols_rho_f = fmt_ols(ols_rho_fmul),
        ols_hash_f = fmt_ols(ols_hash_fmul),
        ols_fme_f = fmt_ols(ols_fme_fmul),
        ols_horner_f = fmt_ols(ols_horner_fmul),
        ols_rho_w = fmt_ols(ols_rho_wall),
        ols_hash_w = fmt_ols(ols_hash_wall),
        ols_fme_w = fmt_ols(ols_fme_wall),
        ols_horner_w = fmt_ols(ols_horner_wall),
        r18_fme_hash_fmul = m18_fme_fmul / m18_hash_fmul.max(1.0),
        r18_horner_fme_fmul = m18_horner_fmul / m18_fme_fmul.max(1.0),
        r18_fme_hash_ram = m18_fme_ram / m18_hash_ram.max(1.0),
        p2b_rows_str = p2b_rows.join(",\n    "),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output parent dir");
    }
    fs::write(&out_path, json_out).expect("write results json");
    eprintln!(
        "Wave 78B complete in {total_wall_s:.3}s: p1a={p1a_parity_exact}/{p1a_parity_total}, p1b={p1b_verified}/{}, p2a_leaks={}, p2b={total_matched_verified}/{total_matched_solves} matched + {total_rho_verified}/{total_rho_solves} rho",
        semiprimes.len(),
        fp_rig_agg.gcd_nontrivial
    );
}
