#![forbid(unsafe_code)]

use prime_isogeny_csidh_dg_ecdlp::{
    build_g2_graph, build_teske_csidh_steps, class_number_neg4p, csidh_apply_vec,
    csidh_mitm_vectorize, dg_fp_spine_mitm, eichler_deuring_count, enumerate_csidh_orbit,
    factor_csidh_primes, fit_ols, g2_mitm_graph, g2_mitm_on_the_fly, is_exact_squarefree_csidh,
    is_prime_u64, j_montgomery, lanczos_ramanujan_gap, neg_exp_vec, pollard_rho_w16,
    run_ordinary_closed_cycle_audit, sample_g2_vertex, sample_ordinary_prime_curve, OlsFit,
    OpsCounter, SplitMix64,
};
use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

// Minimal zero-dep SEEDS.json extractor for our fixed manifest schema.
struct SeedsManifest {
    panel1_prime_gen: u64,
    panel1_pairs: u64,
    panel1_lanczos_init: u64,
    panel1_dg_walks: u64,
    panel2_csidh_primes: u64,
    panel2_commutativity: u64,
    panel2_csidh_targets: u64,
    panel2_ordinary_curves: u64,
    panel2_cycle_points: u64,
    panel3_matched_primes: u64,
    panel3_csidh_targets: u64,
    panel3_g2_pairs: u64,
    panel3_rho_targets: u64,
    panel3_rho_walks: u64,
    panel1_prime_bits: Vec<u32>,
    panel2_prime_bits: Vec<u32>,
    panel3_prime_bits: Vec<u32>,
    p1_pairs_per_prime: usize,
    p1_lanczos_max_iters: usize,
    p1_dg_walk_width: usize,
    p1_dg_step_weight: usize,
    p2_comm_pairs: usize,
    p2_csidh_targets: usize,
    p2_csidh_secret_steps: usize,
    p2_csidh_walk_width: usize,
    p2_csidh_step_weight: usize,
    p2_cycle_points: usize,
    p3_solves_per_prime: usize,
    p3_g2_mix_walk_len: usize,
    p3_csidh_walk_width: usize,
    p3_csidh_step_weight: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').unwrap();
    let tail = rest[colon + 1..].trim_start();
    let end = tail
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(tail.len());
    tail[..end].parse::<u64>().unwrap()
}

fn extract_u32_array(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let open = rest.find('[').unwrap();
    let close = rest[open..].find(']').unwrap();
    rest[open + 1..open + close]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u32>().unwrap())
        .collect()
}

fn load_seeds(path: &Path) -> SeedsManifest {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsManifest {
        panel1_prime_gen: extract_u64(&text, "panel1_prime_gen"),
        panel1_pairs: extract_u64(&text, "panel1_pairs"),
        panel1_lanczos_init: extract_u64(&text, "panel1_lanczos_init"),
        panel1_dg_walks: extract_u64(&text, "panel1_dg_walks"),
        panel2_csidh_primes: extract_u64(&text, "panel2_csidh_primes"),
        panel2_commutativity: extract_u64(&text, "panel2_commutativity"),
        panel2_csidh_targets: extract_u64(&text, "panel2_csidh_targets"),
        panel2_ordinary_curves: extract_u64(&text, "panel2_ordinary_curves"),
        panel2_cycle_points: extract_u64(&text, "panel2_cycle_points"),
        panel3_matched_primes: extract_u64(&text, "panel3_matched_primes"),
        panel3_csidh_targets: extract_u64(&text, "panel3_csidh_targets"),
        panel3_g2_pairs: extract_u64(&text, "panel3_g2_pairs"),
        panel3_rho_targets: extract_u64(&text, "panel3_rho_targets"),
        panel3_rho_walks: extract_u64(&text, "panel3_rho_walks"),
        panel1_prime_bits: extract_u32_array(&text, "panel1_prime_bits"),
        panel2_prime_bits: extract_u32_array(&text, "panel2_prime_bits"),
        panel3_prime_bits: extract_u32_array(&text, "panel3_prime_bits"),
        p1_pairs_per_prime: extract_u64(&text, "pairs_per_prime") as usize,
        p1_lanczos_max_iters: extract_u64(&text, "lanczos_max_iters") as usize,
        p1_dg_walk_width: extract_u64(&text, "dg_walk_width") as usize,
        p1_dg_step_weight: extract_u64(&text, "dg_step_l1_weight") as usize,
        p2_comm_pairs: extract_u64(&text, "commutativity_pairs_per_prime") as usize,
        p2_csidh_targets: extract_u64(&text, "csidh_targets_per_prime") as usize,
        p2_csidh_secret_steps: extract_u64(&text, "csidh_secret_steps") as usize,
        p2_csidh_walk_width: extract_u64(&text, "csidh_walk_width") as usize,
        p2_csidh_step_weight: extract_u64(&text, "csidh_step_l1_weight") as usize,
        p2_cycle_points: extract_u64(&text, "ordinary_cycle_points_per_curve") as usize,
        p3_solves_per_prime: extract_u64(&text, "solves_per_prime_per_solver") as usize,
        p3_g2_mix_walk_len: extract_u64(&text, "g2_mix_walk_len") as usize,
        p3_csidh_walk_width: extract_u64(&text, "csidh_walk_width") as usize,
        p3_csidh_step_weight: extract_u64(&text, "csidh_step_l1_weight") as usize,
    }
}

/// Sample a prime `p == 3 mod 8` of exact bit-length `bits` with >= `min_facs` small odd primes
/// dividing `(p+1)/4` (and exact squarefree CSIDH when `require_squarefree` is true) whose
/// Montgomery Velu action acts transitively on `h(-4p)`.
fn select_prime(
    bits: u32,
    require_squarefree: bool,
    prefer_mod12: Option<u64>,
    used: &mut HashSet<u64>,
    rng: &mut SplitMix64,
) -> (u64, Vec<u64>, usize) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let min_facs = if bits <= 13 { 3 } else { 4 };

    let mut pool: Vec<(u64, Vec<u64>)> = Vec::new();
    let mut p = lo | 3;
    while p % 8 != 3 {
        p += 4;
    }
    while p <= hi {
        if !used.contains(&p) && is_prime_u64(p) {
            if let Some(m12) = prefer_mod12 {
                if p % 12 != m12 {
                    p += 8;
                    continue;
                }
            }
            if require_squarefree {
                if let Some(facs) = is_exact_squarefree_csidh(p) {
                    if facs.len() >= min_facs {
                        pool.push((p, facs));
                    }
                }
            } else {
                let (facs, _) = factor_csidh_primes(p);
                let needed = if bits <= 11 { 2 } else { 3 };
                if facs.len() >= needed {
                    pool.push((p, facs));
                }
            }
        }
        p += 8;
    }
    if pool.is_empty() && prefer_mod12.is_some() {
        return select_prime(bits, require_squarefree, None, used, rng);
    }
    assert!(!pool.is_empty(), "No candidate prime for bits={bits} sqfree={require_squarefree}");

    // Deterministic Fisher-Yates shuffle
    for i in (1..pool.len()).rev() {
        let j = (rng.next_u64() as usize) % (i + 1);
        pool.swap(i, j);
    }

    for (cand_p, facs) in pool {
        let h = class_number_neg4p(cand_p);
        // For bits <= 15 verify full orbit transitivity directly; for bits >= 16 verify small primes
        // generate a large distinct orbit via random walk.
        let transitive = if bits <= 15 {
            enumerate_csidh_orbit(cand_p, &facs).len() == h
        } else {
            let mut ops = OpsCounter::default();
            let mut seen = HashSet::new();
            let mut cur = 0u64;
            seen.insert(cur);
            for _ in 0..80usize {
                let ell = facs[(rng.next_u64() as usize) % facs.len()];
                let sign = if (rng.next_u64() & 1) == 0 { 1 } else { -1 };
                cur = prime_isogeny_csidh_dg_ecdlp::velu_act_prime(cur, ell, sign, cand_p, &mut ops);
                seen.insert(cur);
            }
            seen.len() >= 25
        };
        if transitive {
            used.insert(cand_p);
            return (cand_p, facs, h);
        }
    }
    panic!("No transitive CSIDH prime found for bits={bits}");
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"n\":{},\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
        o.n, o.slope, o.intercept, o.r2, o.se_slope, o.ci95_lo, o.ci95_hi
    )
}

fn fmt_u64_arr(v: &[u64]) -> String {
    let inner: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", inner.join(","))
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = None;
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(args[i].clone());
            }
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            other => panic!("Unknown flag: {other}"),
        }
        i += 1;
    }
    let seeds = load_seeds(Path::new(
        seeds_path.as_deref().expect("--seeds <path> required"),
    ));
    let out_file = out_path.expect("--out <path> required");

    let t_total = Instant::now();

    // ========================================================================
    // PANEL 1: Complete Ramanujan G_2(F_{p^2}) & Live O(p^{1/4}) Delfs-Galbraith
    // ========================================================================
    let t_p1 = Instant::now();
    let mut rng_p1_gen = SplitMix64::new(seeds.panel1_prime_gen);
    let mut rng_p1_pairs = SplitMix64::new(seeds.panel1_pairs);
    let mut rng_p1_lanc = SplitMix64::new(seeds.panel1_lanczos_init);
    let mut rng_p1_dg = SplitMix64::new(seeds.panel1_dg_walks);

    let mut p1_used = HashSet::new();
    let mut p1_rows_json = Vec::new();
    let mut p1_logp = Vec::new();
    let mut p1_log_vg2 = Vec::new();
    let mut p1_log_vfp = Vec::new();
    let mut p1_log_dg = Vec::new();
    let mut p1_log_g2 = Vec::new();
    let mut p1_eichler_exact = 0usize;
    let mut p1_ramanujan_ok = 0usize;
    let mut p1_max_lambda2 = 0.0f64;
    let mut p1_max_sym_err = 0.0f64;
    let mut p1_dg_total = 0usize;
    let mut p1_dg_verified = 0usize;
    let mut p1_g2_total = 0usize;
    let mut p1_g2_verified = 0usize;
    let mut p1_mod12_7 = 0usize;
    let mut p1_mod12_11 = 0usize;

    for (idx, &bits) in seeds.panel1_prime_bits.iter().enumerate() {
        // Alternate p == 7 mod 12 (eps=1) and p == 11 mod 12 (eps=2) across the 18 primes!
        let pref = if idx % 3 == 0 { Some(7) } else { Some(11) };
        let (p, facs, h) = select_prime(bits, false, pref, &mut p1_used, &mut rng_p1_gen);
        if p % 12 == 7 {
            p1_mod12_7 += 1;
        } else {
            p1_mod12_11 += 1;
        }
        let graph = build_g2_graph(p);
        let expected_v = eichler_deuring_count(p);
        let ed_ok = graph.vertices.len() == expected_v;
        assert!(ed_ok, "Eichler-Deuring mismatch at p={p}");
        p1_eichler_exact += usize::from(ed_ok);

        let lanc = lanczos_ramanujan_gap(&graph, seeds.p1_lanczos_max_iters, &mut rng_p1_lanc);
        assert!(lanc.ramanujan_ok, "Ramanujan violation at p={p}");
        p1_ramanujan_ok += usize::from(lanc.ramanujan_ok);
        p1_max_lambda2 = p1_max_lambda2.max(lanc.lambda_2_abs);
        p1_max_sym_err = p1_max_sym_err.max(lanc.symmetry_err);

        // Map floor j-invariants -> Montgomery A for Delfs-Galbraith F_p-spine MITM
        let orbit = enumerate_csidh_orbit(p, &facs);
        assert_eq!(orbit.len(), h);
        let mut j_to_floor_a = HashMap::new();
        for &a in &orbit {
            j_to_floor_a.entry(j_montgomery(a, p)).or_insert(a);
        }
        let dg_table = build_teske_csidh_steps(
            &facs,
            seeds.p1_dg_walk_width,
            seeds.p1_dg_step_weight,
            &mut rng_p1_dg,
        );

        let mut dg_nodes_sum = 0u64;
        let mut g2_nodes_sum = 0u64;
        let mut dg_ok_count = 0usize;
        let mut g2_ok_count = 0usize;
        let nv = graph.vertices.len();
        let nfp = graph.fp_indices.len();

        for _ in 0..seeds.p1_pairs_per_prime {
            // Full G_2(F_{p^2}) MITM on random pair in V(G_2)
            let u = (rng_p1_pairs.next_u64() as usize) % nv;
            let mut v = (rng_p1_pairs.next_u64() as usize) % nv;
            if v == u {
                v = (v + 1) % nv;
            }
            let g2_res = g2_mitm_graph(&graph, u, v);
            assert!(g2_res.verified_phi2_chain);
            g2_nodes_sum += g2_res.nodes_visited;
            g2_ok_count += usize::from(g2_res.verified_phi2_chain);
            p1_g2_total += 1;
            p1_g2_verified += usize::from(g2_res.verified_phi2_chain);

            // Delfs-Galbraith F_p-spine MITM on random pair in V(F_p)
            let fi0 = graph.fp_indices[(rng_p1_pairs.next_u64() as usize) % nfp];
            let mut fi1 = graph.fp_indices[(rng_p1_pairs.next_u64() as usize) % nfp];
            if fi1 == fi0 {
                fi1 = graph.fp_indices[((rng_p1_pairs.next_u64() as usize) + 1) % nfp];
            }
            let j0 = graph.vertices[fi0].re;
            let j1 = graph.vertices[fi1].re;
            let (dg_nodes, dg_ok) =
                dg_fp_spine_mitm(p, j0, j1, &j_to_floor_a, &facs, &dg_table, &mut rng_p1_dg);
            assert!(dg_ok, "DG F_p-spine path verification failed at p={p}");
            dg_nodes_sum += dg_nodes;
            dg_ok_count += usize::from(dg_ok);
            p1_dg_total += 1;
            p1_dg_verified += usize::from(dg_ok);
        }

        let mean_dg = dg_nodes_sum as f64 / seeds.p1_pairs_per_prime as f64;
        let mean_g2 = g2_nodes_sum as f64 / seeds.p1_pairs_per_prime as f64;
        let lp = (p as f64).log2();
        p1_logp.push(lp);
        p1_log_vg2.push((nv as f64).log2());
        p1_log_vfp.push((nfp as f64).log2());
        p1_log_dg.push(mean_dg.log2());
        p1_log_g2.push(mean_g2.log2());

        p1_rows_json.push(format!(
            "{{\"bits\":{bits},\"p\":{p},\"p_mod12\":{},\"v_g2\":{nv},\"eichler_expected\":{expected_v},\"eichler_exact\":{ed_ok},\"v_fp\":{nfp},\"h_neg4p\":{h},\"small_primes\":{},\"lambda_1_err\":{:.3e},\"symmetry_err\":{:.3e},\"lambda_2_abs\":{:.6},\"ramanujan_bound\":{:.6},\"ramanujan_ok\":{},\"dg_mean_nodes\":{:.3},\"g2_mean_nodes\":{:.3},\"g2_over_dg_ratio\":{:.3},\"dg_verified\":{dg_ok_count},\"g2_verified\":{g2_ok_count}}}",
            p % 12,
            fmt_u64_arr(&facs),
            lanc.lambda_1_err,
            lanc.symmetry_err,
            lanc.lambda_2_abs,
            lanc.ramanujan_bound,
            lanc.ramanujan_ok,
            mean_dg,
            mean_g2,
            mean_g2 / mean_dg
        ));
    }
    let p1_wall_s = t_p1.elapsed().as_secs_f64();
    let p1_ols_vg2 = fit_ols(&p1_logp, &p1_log_vg2);
    let p1_ols_vfp = fit_ols(&p1_logp, &p1_log_vfp);
    let p1_ols_dg = fit_ols(&p1_logp, &p1_log_dg);
    let p1_ols_g2 = fit_ols(&p1_logp, &p1_log_g2);

    // ========================================================================
    // PANEL 2: Live Zero-Dep CSIDH (12..18b) vs Ordinary E(F_p) Non-Action Audit
    // ========================================================================
    let t_p2 = Instant::now();
    let mut rng_p2_gen = SplitMix64::new(seeds.panel2_csidh_primes);
    let mut rng_p2_comm = SplitMix64::new(seeds.panel2_commutativity);
    let mut rng_p2_tgt = SplitMix64::new(seeds.panel2_csidh_targets);
    let mut rng_p2_ord = SplitMix64::new(seeds.panel2_ordinary_curves);
    let mut rng_p2_cyc = SplitMix64::new(seeds.panel2_cycle_points);

    let mut p2_used = HashSet::new();
    let mut p2_rows_json = Vec::new();
    let mut p2_logp = Vec::new();
    let mut p2_log_h = Vec::new();
    let mut p2_log_n = Vec::new();
    let mut p2_log_steps = Vec::new();
    let mut p2_log_norm_steps = Vec::new();
    let mut p2_comm_total = 0usize;
    let mut p2_comm_exact = 0usize;
    let mut p2_vec_total = 0usize;
    let mut p2_vec_verified = 0usize;
    let mut p2_ord_pts_total = 0usize;
    let mut p2_ord_pts_collapsed = 0usize;
    let mut p2_ord_targets_collapsed = 0usize;
    let mut p2_ord_total_rank_gain = 0u64;

    for &bits in &seeds.panel2_prime_bits {
        let (p, facs, h) = select_prime(bits, true, None, &mut p2_used, &mut rng_p2_gen);
        let k = facs.len();

        // 2A: Exact cl(O_K) Abelian commutativity & inverse verification
        let mut comm_ok = 0usize;
        let mut ops_comm = OpsCounter::default();
        for _ in 0..seeds.p2_comm_pairs {
            let e1: Vec<i32> = (0..k).map(|_| (rng_p2_comm.gen_range(5) as i32) - 2).collect();
            let e2: Vec<i32> = (0..k).map(|_| (rng_p2_comm.gen_range(5) as i32) - 2).collect();
            let e_sum: Vec<i32> = e1.iter().zip(e2.iter()).map(|(x, y)| x + y).collect();
            let (a1, _) = csidh_apply_vec(0, &facs, &e1, p, &mut ops_comm);
            let (a12, _) = csidh_apply_vec(a1, &facs, &e2, p, &mut ops_comm);
            let (a2, _) = csidh_apply_vec(0, &facs, &e2, p, &mut ops_comm);
            let (a21, _) = csidh_apply_vec(a2, &facs, &e1, p, &mut ops_comm);
            let (asum, _) = csidh_apply_vec(0, &facs, &e_sum, p, &mut ops_comm);
            let (ainv, _) = csidh_apply_vec(a1, &facs, &neg_exp_vec(&e1), p, &mut ops_comm);
            let ok = a12 == a21 && a12 == asum && ainv == 0;
            assert!(ok, "CSIDH Abelian group action law failed at p={p}");
            comm_ok += usize::from(ok);
            p2_comm_total += 1;
            p2_comm_exact += usize::from(ok);
        }

        // 2B: Live O(p^{1/4}) CSIDH MITM vectorization
        let csidh_table = build_teske_csidh_steps(
            &facs,
            seeds.p2_csidh_walk_width,
            seeds.p2_csidh_step_weight,
            &mut rng_p2_tgt,
        );
        let mut steps_sum = 0u64;
        let mut velu_sum = 0u64;
        let mut ops30_sum = 0u64;
        let mut vec_ok = 0usize;
        for _ in 0..seeds.p2_csidh_targets {
            let mut secret = vec![0i32; k];
            for _ in 0..seeds.p2_csidh_secret_steps {
                let idx = (rng_p2_tgt.next_u64() as usize) % k;
                secret[idx] += if (rng_p2_tgt.next_u64() & 1) == 0 { 1 } else { -1 };
            }
            let mut sops = OpsCounter::default();
            let (target_a, _) = csidh_apply_vec(0, &facs, &secret, p, &mut sops);
            let res =
                csidh_mitm_vectorize(0, target_a, &facs, p, &csidh_table, false, &mut rng_p2_tgt);
            assert!(res.verified, "CSIDH MITM verification failed at p={p}");
            steps_sum += res.steps;
            velu_sum += res.velu_isogenies;
            ops30_sum += res.ops.ops30();
            vec_ok += usize::from(res.verified);
            p2_vec_total += 1;
            p2_vec_verified += usize::from(res.verified);
        }

        // 2C: Non-Action / Principal-Cycle Audit on matched ordinary prime-order E(F_p)
        let mut ord_rng = SplitMix64::new(rng_p2_ord.next_u64() ^ rng_p2_cyc.next_u64());
        let ord = run_ordinary_closed_cycle_audit(p, seeds.p2_cycle_points, &mut ord_rng);
        assert_eq!(ord.points_collapsed, seeds.p2_cycle_points);
        assert!(ord.target_collapsed);
        assert_eq!(ord.rank_gain_mod_n, 0);
        p2_ord_pts_total += ord.points_checked;
        p2_ord_pts_collapsed += ord.points_collapsed;
        p2_ord_targets_collapsed += usize::from(ord.target_collapsed);
        p2_ord_total_rank_gain += ord.rank_gain_mod_n;

        let mean_steps = steps_sum as f64 / seeds.p2_csidh_targets as f64;
        let mean_velu = velu_sum as f64 / seeds.p2_csidh_targets as f64;
        let mean_ops30 = ops30_sum as f64 / seeds.p2_csidh_targets as f64;
        let norm_steps = mean_steps / (h as f64).sqrt();

        p2_logp.push((p as f64).log2());
        p2_log_h.push((h as f64).log2());
        p2_log_n.push((ord.order_n as f64).log2());
        p2_log_steps.push(mean_steps.log2());
        p2_log_norm_steps.push(norm_steps.log2());

        p2_rows_json.push(format!(
            "{{\"bits\":{bits},\"p\":{p},\"csidh_primes\":{},\"h_neg4p\":{h},\"comm_pairs\":{},\"comm_exact\":{comm_ok},\"csidh_targets\":{},\"csidh_verified\":{vec_ok},\"csidh_mean_steps\":{:.3},\"csidh_mean_velu\":{:.3},\"csidh_mean_ops30\":{:.1},\"csidh_steps_over_sqrth\":{:.4},\"ordinary_a\":{},\"ordinary_b\":{},\"ordinary_order_n\":{},\"ordinary_trace_t\":{},\"card_ratio_n_over_h\":{:.3},\"cycle_deg\":{},\"cycle_len\":{},\"cycle_lambda\":{},\"cycle_points_collapsed\":{},\"cycle_points_total\":{},\"cycle_target_collapsed\":{},\"cycle_rank_gain_mod_n\":{}}}",
            fmt_u64_arr(&facs),
            seeds.p2_comm_pairs,
            seeds.p2_csidh_targets,
            mean_steps,
            mean_velu,
            mean_ops30,
            norm_steps,
            ord.a,
            ord.b,
            ord.order_n,
            ord.trace_t,
            (ord.order_n as f64) / (h as f64),
            ord.isogeny_deg,
            ord.cycle_len,
            ord.lambda,
            ord.points_collapsed,
            ord.points_checked,
            ord.target_collapsed,
            ord.rank_gain_mod_n
        ));
    }
    let p2_wall_s = t_p2.elapsed().as_secs_f64();
    let p2_ols_h = fit_ols(&p2_logp, &p2_log_h);
    let p2_ols_n = fit_ols(&p2_logp, &p2_log_n);
    let p2_ols_steps = fit_ols(&p2_logp, &p2_log_steps);
    let p2_ols_norm = fit_ols(&p2_logp, &p2_log_norm_steps);

    // ========================================================================
    // PANEL 3: Unified 3-Problem Head-to-Head Over Matched Primes (10..20b)
    // ========================================================================
    let t_p3 = Instant::now();
    let mut rng_p3_gen = SplitMix64::new(seeds.panel3_matched_primes);
    let mut rng_p3_csidh = SplitMix64::new(seeds.panel3_csidh_targets);
    let mut rng_p3_g2 = SplitMix64::new(seeds.panel3_g2_pairs);
    let mut rng_p3_rtgt = SplitMix64::new(seeds.panel3_rho_targets);
    let mut rng_p3_rwalk = SplitMix64::new(seeds.panel3_rho_walks);

    let mut p3_used = HashSet::new();
    let mut p3_rows_json = Vec::new();
    let mut p3_logp = Vec::new();
    let mut p3_log_csidh = Vec::new();
    let mut p3_log_g2 = Vec::new();
    let mut p3_log_rho = Vec::new();
    let mut p3_log_g2_over_csidh = Vec::new();
    let mut p3_log_rho_over_csidh = Vec::new();
    let mut p3_log_rho_over_g2 = Vec::new();
    let mut p3_log_norm_csidh = Vec::new();
    let mut p3_log_norm_g2 = Vec::new();
    let mut p3_log_norm_rho = Vec::new();

    let mut p3_csidh_verified = 0usize;
    let mut p3_g2_verified = 0usize;
    let mut p3_rho_verified = 0usize;
    let mut p3_total_per_solver = 0usize;
    let mut p3_max_rho_bytes = 0usize;
    let mut p3_20b_ratio_rho_over_csidh = 0.0f64;
    let mut p3_20b_ratio_g2_over_csidh = 0.0f64;

    for &bits in &seeds.panel3_prime_bits {
        let req_sq = bits >= 12;
        let (p, facs, h) = select_prime(bits, req_sq, None, &mut p3_used, &mut rng_p3_gen);
        let v_g2 = eichler_deuring_count(p);
        let (ord_curve, ord_n, ord_g) = sample_ordinary_prime_curve(p, &mut rng_p3_rtgt);

        let k = facs.len();
        let csidh_table = build_teske_csidh_steps(
            &facs,
            seeds.p3_csidh_walk_width,
            seeds.p3_csidh_step_weight,
            &mut rng_p3_csidh,
        );

        let mut csidh_steps_sum = 0u64;
        let mut g2_nodes_sum = 0u64;
        let mut rho_steps_sum = 0u64;
        let mut rho_ops30_sum = 0u64;
        let mut c_ok = 0usize;
        let mut g_ok = 0usize;
        let mut r_ok = 0usize;

        for _ in 0..seeds.p3_solves_per_prime {
            // 1. Live F_p-supersingular CSIDH / Delfs-Galbraith MITM (O(p^{1/4}))
            let mut secret = vec![0i32; k];
            for _ in 0..36 {
                let idx = (rng_p3_csidh.next_u64() as usize) % k;
                secret[idx] += if (rng_p3_csidh.next_u64() & 1) == 0 { 1 } else { -1 };
            }
            let mut sops = OpsCounter::default();
            let (target_a, _) = csidh_apply_vec(0, &facs, &secret, p, &mut sops);
            let cres =
                csidh_mitm_vectorize(0, target_a, &facs, p, &csidh_table, false, &mut rng_p3_csidh);
            assert!(cres.verified);
            csidh_steps_sum += cres.steps;
            c_ok += usize::from(cres.verified);

            // 2. Live Full G_2(F_{p^2}) 2-Isogeny MITM (O(p^{1/2}))
            let s_v = sample_g2_vertex(p, seeds.p3_g2_mix_walk_len, &mut rng_p3_g2);
            let t_v = sample_g2_vertex(p, seeds.p3_g2_mix_walk_len, &mut rng_p3_g2);
            let gres = g2_mitm_on_the_fly(p, s_v, t_v);
            assert!(gres.verified_phi2_chain);
            g2_nodes_sum += gres.nodes_visited;
            g_ok += usize::from(gres.verified_phi2_chain);

            // 3. Cold Ordinary Prime-Order E(F_p) W=16 Pollard Rho (O(p^{1/2}), O(1) RAM)
            let k_sec = 2 + rng_p3_rtgt.gen_range(ord_n - 3);
            let mut qops = OpsCounter::default();
            let q_pt = ord_curve.mul(ord_g, k_sec, &mut qops);
            let rres = pollard_rho_w16(ord_curve, ord_n, ord_g, q_pt, &mut rng_p3_rwalk);
            assert!(rres.verified && rres.k_rec == k_sec);
            rho_steps_sum += rres.steps;
            rho_ops30_sum += rres.ops.ops30();
            p3_max_rho_bytes = p3_max_rho_bytes.max(rres.peak_bytes);
            r_ok += usize::from(rres.verified);

            p3_total_per_solver += 1;
            p3_csidh_verified += usize::from(cres.verified);
            p3_g2_verified += usize::from(gres.verified_phi2_chain);
            p3_rho_verified += usize::from(rres.verified);
        }

        let ns = seeds.p3_solves_per_prime as f64;
        let mean_c = csidh_steps_sum as f64 / ns;
        let mean_g = g2_nodes_sum as f64 / ns;
        let mean_r = rho_steps_sum as f64 / ns;
        let mean_r_ops30 = rho_ops30_sum as f64 / ns;
        let norm_c = mean_c / (h as f64).sqrt();
        let norm_g = mean_g / (v_g2 as f64).sqrt();
        let norm_r = mean_r / (ord_n as f64).sqrt();
        let r_g_c = mean_g / mean_c;
        let r_rho_c = mean_r / mean_c;
        let r_rho_g = mean_r / mean_g;

        if bits == 20 {
            p3_20b_ratio_rho_over_csidh = r_rho_c;
            p3_20b_ratio_g2_over_csidh = r_g_c;
        }

        p3_logp.push((p as f64).log2());
        p3_log_csidh.push(mean_c.log2());
        p3_log_g2.push(mean_g.log2());
        p3_log_rho.push(mean_r.log2());
        p3_log_g2_over_csidh.push(r_g_c.log2());
        p3_log_rho_over_csidh.push(r_rho_c.log2());
        p3_log_rho_over_g2.push(r_rho_g.log2());
        p3_log_norm_csidh.push(norm_c.log2());
        p3_log_norm_g2.push(norm_g.log2());
        p3_log_norm_rho.push(norm_r.log2());

        p3_rows_json.push(format!(
            "{{\"bits\":{bits},\"p\":{p},\"h_neg4p\":{h},\"v_g2\":{v_g2},\"ordinary_n\":{ord_n},\"csidh_mean_steps\":{:.3},\"g2_mean_nodes\":{:.3},\"rho_mean_steps\":{:.3},\"rho_mean_ops30\":{:.1},\"csidh_norm_sqrtx\":{:.4},\"g2_norm_sqrtx\":{:.4},\"rho_norm_sqrtx\":{:.4},\"g2_over_csidh\":{:.3},\"rho_over_csidh\":{:.3},\"rho_over_g2\":{:.3},\"csidh_verified\":{c_ok},\"g2_verified\":{g_ok},\"rho_verified\":{r_ok}}}",
            mean_c,
            mean_g,
            mean_r,
            mean_r_ops30,
            norm_c,
            norm_g,
            norm_r,
            r_g_c,
            r_rho_c,
            r_rho_g
        ));
    }
    let p3_wall_s = t_p3.elapsed().as_secs_f64();
    let total_wall_s = t_total.elapsed().as_secs_f64();

    let p3_ols_csidh = fit_ols(&p3_logp, &p3_log_csidh);
    let p3_ols_g2 = fit_ols(&p3_logp, &p3_log_g2);
    let p3_ols_rho = fit_ols(&p3_logp, &p3_log_rho);
    let p3_ols_g2_over_c = fit_ols(&p3_logp, &p3_log_g2_over_csidh);
    let p3_ols_rho_over_c = fit_ols(&p3_logp, &p3_log_rho_over_csidh);
    let p3_ols_rho_over_g2 = fit_ols(&p3_logp, &p3_log_rho_over_g2);
    let p3_ols_norm_c = fit_ols(&p3_logp, &p3_log_norm_csidh);
    let p3_ols_norm_g = fit_ols(&p3_logp, &p3_log_norm_g2);
    let p3_ols_norm_r = fit_ols(&p3_logp, &p3_log_norm_rho);

    let json = format!(
        "{{\n\
         \"study_id\": \"PRIME-ISOGENY-GRAPH-CSIDH-DELFS-GALBRAITH-VS-ECDLP-20261225\",\n\
         \"total_wall_s\": {:.4},\n\
         \"panel1_wall_s\": {:.4},\n\
         \"panel2_wall_s\": {:.4},\n\
         \"panel3_wall_s\": {:.4},\n\
         \"panel1_summary\": {{\n\
           \"total_primes\": {},\n\
           \"p_mod12_eq7\": {},\n\
           \"p_mod12_eq11\": {},\n\
           \"eichler_deuring_exact\": {},\n\
           \"ramanujan_ok\": {},\n\
           \"max_lambda2_abs\": {:.6},\n\
           \"ramanujan_bound\": {:.6},\n\
           \"max_symmetry_err\": {:.3e},\n\
           \"dg_total_pairs\": {},\n\
           \"dg_verified_pairs\": {},\n\
           \"g2_total_pairs\": {},\n\
           \"g2_verified_pairs\": {},\n\
           \"ols_v_g2\": {},\n\
           \"ols_v_fp\": {},\n\
           \"ols_dg_nodes\": {},\n\
           \"ols_g2_nodes\": {}\n\
         }},\n\
         \"panel2_summary\": {{\n\
           \"total_primes\": {},\n\
           \"comm_total_pairs\": {},\n\
           \"comm_exact_pairs\": {},\n\
           \"csidh_total_targets\": {},\n\
           \"csidh_verified_targets\": {},\n\
           \"ordinary_points_total\": {},\n\
           \"ordinary_points_collapsed\": {},\n\
           \"ordinary_targets_collapsed\": {},\n\
           \"ordinary_total_rank_gain\": {},\n\
           \"ols_h_neg4p\": {},\n\
           \"ols_ordinary_n\": {},\n\
           \"ols_csidh_steps\": {},\n\
           \"ols_csidh_norm_sqrth\": {}\n\
         }},\n\
         \"panel3_summary\": {{\n\
           \"total_primes\": {},\n\
           \"solves_per_solver\": {},\n\
           \"csidh_verified\": {},\n\
           \"g2_verified\": {},\n\
           \"rho_verified\": {},\n\
           \"max_rho_peak_bytes\": {},\n\
           \"bits_20_rho_over_csidh\": {:.3},\n\
           \"bits_20_g2_over_csidh\": {:.3},\n\
           \"ols_csidh_steps\": {},\n\
           \"ols_g2_nodes\": {},\n\
           \"ols_rho_steps\": {},\n\
           \"ols_g2_over_csidh\": {},\n\
           \"ols_rho_over_csidh\": {},\n\
           \"ols_rho_over_g2\": {},\n\
           \"ols_norm_csidh\": {},\n\
           \"ols_norm_g2\": {},\n\
           \"ols_norm_rho\": {}\n\
         }},\n\
         \"panel1_rows\": [\n  {}\n],\n\
         \"panel2_rows\": [\n  {}\n],\n\
         \"panel3_rows\": [\n  {}\n]\n\
         }}\n",
        total_wall_s,
        p1_wall_s,
        p2_wall_s,
        p3_wall_s,
        seeds.panel1_prime_bits.len(),
        p1_mod12_7,
        p1_mod12_11,
        p1_eichler_exact,
        p1_ramanujan_ok,
        p1_max_lambda2,
        2.0 * std::f64::consts::SQRT_2,
        p1_max_sym_err,
        p1_dg_total,
        p1_dg_verified,
        p1_g2_total,
        p1_g2_verified,
        fmt_ols(&p1_ols_vg2),
        fmt_ols(&p1_ols_vfp),
        fmt_ols(&p1_ols_dg),
        fmt_ols(&p1_ols_g2),
        seeds.panel2_prime_bits.len(),
        p2_comm_total,
        p2_comm_exact,
        p2_vec_total,
        p2_vec_verified,
        p2_ord_pts_total,
        p2_ord_pts_collapsed,
        p2_ord_targets_collapsed,
        p2_ord_total_rank_gain,
        fmt_ols(&p2_ols_h),
        fmt_ols(&p2_ols_n),
        fmt_ols(&p2_ols_steps),
        fmt_ols(&p2_ols_norm),
        seeds.panel3_prime_bits.len(),
        p3_total_per_solver,
        p3_csidh_verified,
        p3_g2_verified,
        p3_rho_verified,
        p3_max_rho_bytes,
        p3_20b_ratio_rho_over_csidh,
        p3_20b_ratio_g2_over_csidh,
        fmt_ols(&p3_ols_csidh),
        fmt_ols(&p3_ols_g2),
        fmt_ols(&p3_ols_rho),
        fmt_ols(&p3_ols_g2_over_c),
        fmt_ols(&p3_ols_rho_over_c),
        fmt_ols(&p3_ols_rho_over_g2),
        fmt_ols(&p3_ols_norm_c),
        fmt_ols(&p3_ols_norm_g),
        fmt_ols(&p3_ols_norm_r),
        p1_rows_json.join(",\n  "),
        p2_rows_json.join(",\n  "),
        p3_rows_json.join(",\n  "),
    );

    if let Some(parent) = Path::new(&out_file).parent() {
        fs::create_dir_all(parent).expect("create_dir_all failed");
    }
    fs::write(&out_file, json).expect("failed to write results.json");
    eprintln!(
        "Wave 71B completed in {:.3}s (P1={:.3}s, P2={:.3}s, P3={:.3}s) -> {}",
        total_wall_s, p1_wall_s, p2_wall_s, p3_wall_s, out_file
    );
    eprintln!(
        "  P1: {}/{} Eichler-Deuring, {}/{} Ramanujan (max |lam2|={:.4}), |V(Fp)| slope={:.4}, DG slope={:.4} vs G2 slope={:.4}",
        p1_eichler_exact,
        seeds.panel1_prime_bits.len(),
        p1_ramanujan_ok,
        seeds.panel1_prime_bits.len(),
        p1_max_lambda2,
        p1_ols_vfp.slope,
        p1_ols_dg.slope,
        p1_ols_g2.slope
    );
    eprintln!(
        "  P2: {}/{} comm, {}/{} CSIDH MITM (slope={:.4}, norm={:.4}), ord |E| slope={:.4}, {}/{} cycle collapse (rank_gain={})",
        p2_comm_exact,
        p2_comm_total,
        p2_vec_verified,
        p2_vec_total,
        p2_ols_steps.slope,
        p2_ols_norm.slope,
        p2_ols_n.slope,
        p2_ord_pts_collapsed,
        p2_ord_pts_total,
        p2_ord_total_rank_gain
    );
    eprintln!(
        "  P3 (10..20b): {}/{}/{} verified, slopes CSIDH={:.4}, G2={:.4}, Rho={:.4} ({} B); ratios G2/C={:.4}, Rho/C={:.4}, Rho/G2={:.4}",
        p3_csidh_verified,
        p3_g2_verified,
        p3_rho_verified,
        p3_ols_csidh.slope,
        p3_ols_g2.slope,
        p3_ols_rho.slope,
        p3_max_rho_bytes,
        p3_ols_g2_over_c.slope,
        p3_ols_rho_over_c.slope,
        p3_ols_rho_over_g2.slope
    );
}
