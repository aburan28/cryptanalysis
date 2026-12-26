#![forbid(unsafe_code)]

use prime_hypergraph_molloy_xorsat::{
    degree_and_clique_stats, exact_fn_rank_and_kernel, generate_prime_order_curve,
    harvest_live_k3_relations, harvest_live_k4_relations, interpolate_crossing, ols_fit,
    sample_planted_clique_hypergraph, sample_uniform_hypergraph, solve_ecdlp_pollard_rho_w16_neg,
    solve_ecdlp_s3_ic_m2, solve_ecdlp_s4_ic_m3, two_core_fn_nullity, OpCounter, PairSumTable,
    SplitMix64,
};
use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn parse_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let colon = after.find(':').expect("colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().expect("valid u64")
}

fn mean_std(vals: &[f64]) -> (f64, f64) {
    let n = vals.len() as f64;
    let m = vals.iter().sum::<f64>() / n;
    let v = vals
        .iter()
        .map(|&x| {
            let d = x - m;
            d * d
        })
        .sum::<f64>()
        / n;
    (m, v.sqrt())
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
            other => panic!("unknown arg: {other}"),
        }
    }
    assert!(!seeds_path.is_empty(), "--seeds is required");
    assert!(!out_path.is_empty(), "--out is required");

    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let prime_mod = parse_u64_field(&seeds_text, "prime_modulus");
    let s_p1 = parse_u64_field(&seeds_text, "panel1_random_hypergraph");
    let s_p2 = parse_u64_field(&seeds_text, "panel2_planted_clique");
    let s_curve = parse_u64_field(&seeds_text, "panel3_curve_gen");
    let s_target = parse_u64_field(&seeds_text, "panel3_target_q");
    let s_hk3 = parse_u64_field(&seeds_text, "panel3_harvest_k3");
    let s_hk4 = parse_u64_field(&seeds_text, "panel3_harvest_k4");
    let s_null = parse_u64_field(&seeds_text, "panel3_matched_null");
    let s_e2e_s4 = parse_u64_field(&seeds_text, "panel4_e2e_s4");
    let s_e2e_s3 = parse_u64_field(&seeds_text, "panel4_e2e_s3");
    let s_e2e_rho = parse_u64_field(&seeds_text, "panel4_e2e_rho");

    let t_total = Instant::now();

    // =========================================================================
    // PANEL 1: Live Positive Control A — Uniform Random H_k(n, m) (k = 2, 3, 4)
    // =========================================================================
    let t_p1 = Instant::now();
    let p1_ratios = [
        0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.74, 0.77, 0.79, 0.81, 0.82, 0.84, 0.86, 0.88,
        0.90, 0.91, 0.92, 0.94, 0.95, 0.97, 0.98, 0.99, 1.00, 1.05, 1.10,
    ];
    let p1_ns = [(128usize, 24usize), (256usize, 16usize), (512usize, 12usize)];
    let mut rng_p1 = SplitMix64::new(s_p1);

    let mut full_vs_core_checks = 0usize;
    let mut full_vs_core_mismatches = 0usize;
    let mut empty_core_nonzero_ker = 0usize;
    let mut p1_rows_json = Vec::new();
    let mut p1_landmarks_json = Vec::new();

    for &k in &[2usize, 3, 4] {
        for &(n, trials) in &p1_ns {
            let mut v_curve = Vec::with_capacity(p1_ratios.len());
            let mut ker_curve = Vec::with_capacity(p1_ratios.len());
            let mut v_at_95 = 0.0;
            let mut e_at_95 = 0.0;
            let mut v_at_100 = 0.0;
            let mut e_at_100 = 0.0;
            let mut max_jump = 0.0f64;
            let mut jump_r = 0.0f64;
            let mut prev_v = 0.0f64;

            for (ri, &r) in p1_ratios.iter().enumerate() {
                let m = (r * n as f64).round() as usize;
                let mut vs = Vec::with_capacity(trials);
                let mut es = Vec::with_capacity(trials);
                let mut nulls = Vec::with_capacity(trials);
                let mut ker_hits = 0usize;

                for _ in 0..trials {
                    let edges = sample_uniform_hypergraph(n, m, k, &mut rng_p1);
                    let (tc, core_total_rank, nullity, _) =
                        two_core_fn_nullity(n, &edges, prime_mod);
                    if tc.core_edges == 0 && nullity != 0 {
                        empty_core_nonzero_ker += 1;
                    }
                    if n == 128 {
                        let full_rows: Vec<Vec<(u32, u64)>> =
                            edges.iter().map(|e| e.to_sparse_row(prime_mod)).collect();
                        let (full_rank, _, _) =
                            exact_fn_rank_and_kernel(n, &full_rows, prime_mod, false);
                        full_vs_core_checks += 1;
                        if full_rank != core_total_rank {
                            full_vs_core_mismatches += 1;
                        }
                    }
                    vs.push(tc.v_frac);
                    es.push(tc.e_frac);
                    nulls.push(nullity as f64);
                    if nullity > 0 {
                        ker_hits += 1;
                    }
                }
                let (v_mean, v_std) = mean_std(&vs);
                let (e_mean, e_std) = mean_std(&es);
                let (null_mean, _) = mean_std(&nulls);
                let p_ker = ker_hits as f64 / trials as f64;
                v_curve.push(v_mean);
                ker_curve.push(p_ker);

                if ri > 0 {
                    let jump = v_mean - prev_v;
                    if jump > max_jump {
                        max_jump = jump;
                        jump_r = 0.5 * (p1_ratios[ri - 1] + r);
                    }
                }
                prev_v = v_mean;
                if (r - 0.95).abs() < 1e-9 {
                    v_at_95 = v_mean;
                    e_at_95 = e_mean;
                }
                if (r - 1.00).abs() < 1e-9 {
                    v_at_100 = v_mean;
                    e_at_100 = e_mean;
                }
                p1_rows_json.push(format!(
                    "{{\"k\":{k},\"n\":{n},\"r\":{r:.4},\"m\":{m},\"trials\":{trials},\
\"v_core_mean\":{v_mean:.6},\"v_core_std\":{v_std:.6},\
\"e_core_mean\":{e_mean:.6},\"e_core_std\":{e_std:.6},\
\"p_ker_pos\":{p_ker:.6},\"mean_nullity\":{null_mean:.6}}}"
                ));
            }
            let c_target = match k {
                2 => 0.05,
                3 => 0.25,
                _ => 0.35,
            };
            let c_k_hat = interpolate_crossing(&p1_ratios, &v_curve, c_target);
            let c_k_star_hat = interpolate_crossing(&p1_ratios, &ker_curve, 0.50);
            let (theory_c, theory_c_star) = match k {
                2 => (0.50000, 0.50000),
                3 => (0.81847, 0.91794),
                _ => (0.77228, 0.97677),
            };
            p1_landmarks_json.push(format!(
                "{{\"k\":{k},\"n\":{n},\"theory_c_k\":{theory_c:.5},\"emp_c_k\":{c_k_hat:.5},\
\"theory_c_k_star\":{theory_c_star:.5},\"emp_c_k_star\":{c_k_star_hat:.5},\
\"max_v_step\":{max_jump:.5},\"max_v_step_r\":{jump_r:.4},\
\"v_core_r095\":{v_at_95:.5},\"e_core_r095\":{e_at_95:.5},\
\"v_core_r100\":{v_at_100:.5},\"e_core_r100\":{e_at_100:.5}}}"
            ));
        }
    }
    let p1_wall_ms = t_p1.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 2: Live Positive Control B — Planted 15% Subgroup-Clique Control
    // =========================================================================
    let t_p2 = Instant::now();
    let p2_ratios = [0.15, 0.20, 0.25, 0.30, 0.35, 0.45, 0.60];
    let p2_trials = 20usize;
    let mut rng_p2 = SplitMix64::new(s_p2);
    let mut p2_rows_json = Vec::new();
    let mut p2_min_z_f15_r035 = f64::INFINITY;
    let mut p2_min_z_vcore_r035 = f64::INFINITY;
    let mut p2_min_ker_rate_r035 = 1.0f64;
    let mut p2_max_null_ker_rate_r035 = 0.0f64;

    for &k in &[3usize, 4] {
        for &n in &[128usize, 256, 512] {
            let c_size = (0.15 * n as f64).floor() as usize;
            for &r in &p2_ratios {
                let m = (r * n as f64).round() as usize;
                let mut pl_v = Vec::with_capacity(p2_trials);
                let mut pl_ker = 0usize;
                let mut pl_f15 = Vec::with_capacity(p2_trials);
                let mut pl_fano = Vec::with_capacity(p2_trials);

                let mut nu_v = Vec::with_capacity(p2_trials);
                let mut nu_ker = 0usize;
                let mut nu_f15 = Vec::with_capacity(p2_trials);
                let mut nu_fano = Vec::with_capacity(p2_trials);

                for _ in 0..p2_trials {
                    let pe = sample_planted_clique_hypergraph(n, m, k, c_size, 0.70, &mut rng_p2);
                    let (ptc, _, pnull, _) = two_core_fn_nullity(n, &pe, prime_mod);
                    let pst = degree_and_clique_stats(n, k, &pe);
                    pl_v.push(ptc.v_frac);
                    if pnull > 0 {
                        pl_ker += 1;
                    }
                    pl_f15.push(pst.f15_clique_conc);
                    pl_fano.push(pst.fano);

                    let ue = sample_uniform_hypergraph(n, m, k, &mut rng_p2);
                    let (utc, _, unull, _) = two_core_fn_nullity(n, &ue, prime_mod);
                    let ust = degree_and_clique_stats(n, k, &ue);
                    nu_v.push(utc.v_frac);
                    if unull > 0 {
                        nu_ker += 1;
                    }
                    nu_f15.push(ust.f15_clique_conc);
                    nu_fano.push(ust.fano);
                }

                let (pv_m, pv_s) = mean_std(&pl_v);
                let (nv_m, nv_s) = mean_std(&nu_v);
                let (pf_m, pf_s) = mean_std(&pl_f15);
                let (nf_m, nf_s) = mean_std(&nu_f15);
                let (pfa_m, pfa_s) = mean_std(&pl_fano);
                let (nfa_m, nfa_s) = mean_std(&nu_fano);

                let t_f = p2_trials as f64;
                let se_v = ((pv_s * pv_s + nv_s * nv_s) / t_f).sqrt().max(1e-6);
                let z_vcore = (pv_m - nv_m) / se_v;
                let se_f15 = ((pf_s * pf_s + nf_s * nf_s) / t_f).sqrt().max(1e-6);
                let z_f15 = (pf_m - nf_m) / se_f15;
                let se_fano = ((pfa_s * pfa_s + nfa_s * nfa_s) / t_f).sqrt().max(1e-6);
                let z_fano = (pfa_m - nfa_m) / se_fano;

                let p_pl_ker = pl_ker as f64 / t_f;
                let p_nu_ker = nu_ker as f64 / t_f;

                if (r - 0.35).abs() < 1e-9 {
                    p2_min_z_f15_r035 = p2_min_z_f15_r035.min(z_f15);
                    p2_min_z_vcore_r035 = p2_min_z_vcore_r035.min(z_vcore);
                    p2_min_ker_rate_r035 = p2_min_ker_rate_r035.min(p_pl_ker);
                    p2_max_null_ker_rate_r035 = p2_max_null_ker_rate_r035.max(p_nu_ker);
                }

                p2_rows_json.push(format!(
                    "{{\"k\":{k},\"n\":{n},\"c_size\":{c_size},\"r\":{r:.4},\"m\":{m},\
\"planted_v_core\":{pv_m:.6},\"null_v_core\":{nv_m:.6},\"z_v_core\":{z_vcore:.3},\
\"planted_p_ker\":{p_pl_ker:.6},\"null_p_ker\":{p_nu_ker:.6},\
\"planted_f15\":{pf_m:.6},\"null_f15\":{nf_m:.6},\"z_f15\":{z_f15:.3},\
\"planted_fano\":{pfa_m:.6},\"null_fano\":{nfa_m:.6},\"z_fano\":{z_fano:.3}}}"
                ));
            }
        }
    }
    let p2_wall_ms = t_p2.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 3: Core Cold Prime-Field E(F_p) Audit (28 Curves, 12b..18b)
    // =========================================================================
    let t_p3 = Instant::now();
    let curve_bits: [u32; 28] = [
        12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17,
        17, 18, 18, 18, 18,
    ];
    let fb_size_for_bits = |b: u32| -> usize {
        if b <= 14 {
            64
        } else if b <= 16 {
            128
        } else {
            256
        }
    };
    let p3_ratios = [
        0.65, 0.70, 0.75, 0.78, 0.80, 0.82, 0.85, 0.88, 0.90, 0.92, 0.95, 0.98, 1.00, 1.02, 1.05,
    ];
    let null_trials = 40usize;

    let mut rng_curve = SplitMix64::new(s_curve);
    let mut rng_target = SplitMix64::new(s_target);
    let mut rng_hk3 = SplitMix64::new(s_hk3);
    let mut rng_hk4 = SplitMix64::new(s_hk4);
    let mut rng_null = SplitMix64::new(s_null);

    let mut curves = Vec::with_capacity(curve_bits.len());
    let mut targets = Vec::with_capacity(curve_bits.len());
    let mut k_secrets = Vec::with_capacity(curve_bits.len());
    for &b in &curve_bits {
        let c = generate_prime_order_curve(b, &mut rng_curve);
        let k_sec = rng_target.next_u64_range(2, c.order - 1);
        let q = c.scalar_mul(c.g, k_sec);
        curves.push(c);
        k_secrets.push(k_sec);
        targets.push(q);
    }

    // Precompute matched uniform random H_k(|B|, m) baselines for (k in {3,4}, |B| in {64,128,256}, r)
    #[derive(Clone, Copy)]
    struct NullMoment {
        v_mean: f64,
        v_std: f64,
        e_mean: f64,
        p_ker: f64,
        fano_mean: f64,
        fano_std: f64,
        f15_mean: f64,
        f15_std: f64,
    }
    let mut null_table: HashMap<(usize, usize, usize), NullMoment> = HashMap::new();
    for &k in &[3usize, 4] {
        for &nb in &[64usize, 128, 256] {
            for (ri, &r) in p3_ratios.iter().enumerate() {
                let m = (r * nb as f64).round() as usize;
                let mut vs = Vec::with_capacity(null_trials);
                let mut es = Vec::with_capacity(null_trials);
                let mut fanos = Vec::with_capacity(null_trials);
                let mut f15s = Vec::with_capacity(null_trials);
                let mut kers = 0usize;
                for _ in 0..null_trials {
                    let ue = sample_uniform_hypergraph(nb, m, k, &mut rng_null);
                    let (tc, _, nullity, _) = two_core_fn_nullity(nb, &ue, prime_mod);
                    let st = degree_and_clique_stats(nb, k, &ue);
                    vs.push(tc.v_frac);
                    es.push(tc.e_frac);
                    fanos.push(st.fano);
                    f15s.push(st.f15_clique_conc);
                    if nullity > 0 {
                        kers += 1;
                    }
                }
                let (v_mean, v_std) = mean_std(&vs);
                let (e_mean, _) = mean_std(&es);
                let (fano_mean, fano_std) = mean_std(&fanos);
                let (f15_mean, f15_std) = mean_std(&f15s);
                null_table.insert(
                    (k, nb, ri),
                    NullMoment {
                        v_mean,
                        v_std,
                        e_mean,
                        p_ker: kers as f64 / null_trials as f64,
                        fano_mean,
                        fano_std,
                        f15_mean,
                        f15_std,
                    },
                );
            }
        }
    }

    // Harvest real E(F_p) k=3 (S_4) and k=4 (S_5) hypergraphs across all 28 curves
    let mut total_k3_rels_verified = 0usize;
    let mut total_k4_rels_verified = 0usize;
    let mut early_ker_k3_le_080 = 0usize;
    let mut early_ker_k4_le_090 = 0usize;

    // Accumulate per-(k, ri) standardized observations across the 28 curves
    type CurveObs = (f64, f64, f64, f64, f64, NullMoment);
    type NbObs = (f64, f64, f64, f64, f64);
    let mut p3_obs: HashMap<(usize, usize), Vec<CurveObs>> = HashMap::new();
    let mut p3_obs_by_nb: HashMap<(usize, usize, usize), Vec<NbObs>> = HashMap::new();
    let mut p3_curves_json = Vec::new();

    for (ci, curve) in curves.iter().enumerate() {
        let bits = curve_bits[ci];
        let nb = fb_size_for_bits(bits);
        let q = targets[ci];
        let (fb, x_bound) = curve.coordinate_factor_base(nb);
        assert_eq!(fb.len(), nb);
        let mut dummy_ops = OpCounter::default();
        let t2 = PairSumTable::build(curve, &fb, &mut dummy_ops);
        let max_m = (1.05 * nb as f64).round() as usize;

        let (e3, v3) = harvest_live_k3_relations(curve, q, &fb, &t2, max_m, &mut rng_hk3);
        let (e4, v4) = harvest_live_k4_relations(curve, q, &fb, &t2, max_m, &mut rng_hk4);
        total_k3_rels_verified += v3;
        total_k4_rels_verified += v4;

        let mut k3_v95 = 0.0;
        let mut k4_v95 = 0.0;
        let mut k3_ker100 = 0usize;
        let mut k4_ker100 = 0usize;

        for (k, edges_all) in [(3usize, &e3), (4usize, &e4)] {
            for (ri, &r) in p3_ratios.iter().enumerate() {
                let m = (r * nb as f64).round() as usize;
                let prefix = &edges_all[..m];
                let (tc, _, nullity, _) = two_core_fn_nullity(nb, prefix, curve.order);
                let st = degree_and_clique_stats(nb, k, prefix);
                let ker_ind = if nullity > 0 { 1.0 } else { 0.0 };
                if k == 3 && r <= 0.80 + 1e-9 && nullity > 0 {
                    early_ker_k3_le_080 += 1;
                }
                if k == 4 && r <= 0.90 + 1e-9 && nullity > 0 {
                    early_ker_k4_le_090 += 1;
                }
                if (r - 0.95).abs() < 1e-9 {
                    if k == 3 {
                        k3_v95 = tc.v_frac;
                    } else {
                        k4_v95 = tc.v_frac;
                    }
                }
                if (r - 1.00).abs() < 1e-9 {
                    if k == 3 {
                        k3_ker100 = nullity;
                    } else {
                        k4_ker100 = nullity;
                    }
                }
                let nm = null_table[&(k, nb, ri)];
                p3_obs
                    .entry((k, ri))
                    .or_default()
                    .push((tc.v_frac, tc.e_frac, ker_ind, st.fano, st.f15_clique_conc, nm));
                p3_obs_by_nb
                    .entry((k, nb, ri))
                    .or_default()
                    .push((tc.v_frac, tc.e_frac, ker_ind, st.fano, st.f15_clique_conc));
            }
        }
        p3_curves_json.push(format!(
            "{{\"idx\":{ci},\"bits\":{bits},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\
\"fb_size\":{nb},\"x_bound\":{x_bound},\"k3_v_core_r095\":{k3_v95:.5},\
\"k4_v_core_r095\":{k4_v95:.5},\"k3_nullity_r100\":{k3_ker100},\"k4_nullity_r100\":{k4_ker100}}}",
            curve.p, curve.a, curve.b, curve.order
        ));
    }

    // Aggregate Z-scores across all 28 curves for each (k, r)
    let mut p3_summary_rows_json = Vec::new();
    let mut max_abs_z_vcore = 0.0f64;
    let mut max_abs_z_fano = 0.0f64;
    let mut max_abs_z_f15 = 0.0f64;
    let mut max_abs_z_ker = 0.0f64;
    let mut k3_real_v95 = 0.0;
    let mut k3_real_v100 = 0.0;
    let mut k4_real_v95 = 0.0;
    let mut k4_real_v100 = 0.0;
    let mut k3_emp_c_star = 0.0;
    let mut k4_emp_c_star = 0.0;
    let mut k3_null_c_star = 0.0;
    let mut k4_null_c_star = 0.0;

    for &k in &[3usize, 4] {
        let mut real_ker_curve = Vec::with_capacity(p3_ratios.len());
        let mut null_ker_curve = Vec::with_capacity(p3_ratios.len());
        for (ri, &r) in p3_ratios.iter().enumerate() {
            let vec = &p3_obs[&(k, ri)];
            let nc = vec.len() as f64;
            let real_v = vec.iter().map(|x| x.0).sum::<f64>() / nc;
            let real_e = vec.iter().map(|x| x.1).sum::<f64>() / nc;
            let real_ker = vec.iter().map(|x| x.2).sum::<f64>() / nc;
            let real_fano = vec.iter().map(|x| x.3).sum::<f64>() / nc;
            let real_f15 = vec.iter().map(|x| x.4).sum::<f64>() / nc;

            let null_v = vec.iter().map(|x| x.5.v_mean).sum::<f64>() / nc;
            let null_e = vec.iter().map(|x| x.5.e_mean).sum::<f64>() / nc;
            let null_ker = vec.iter().map(|x| x.5.p_ker).sum::<f64>() / nc;
            let null_fano = vec.iter().map(|x| x.5.fano_mean).sum::<f64>() / nc;
            let null_f15 = vec.iter().map(|x| x.5.f15_mean).sum::<f64>() / nc;

            // Matched-curve variance of the average under null: (1 / nc^2) * sum_i var_null_i
            // plus finite-sample null-mean estimation variance factor (1 + 1/null_trials)
            let var_factor = 1.0 + 1.0 / (null_trials as f64);
            let se_v = (vec.iter().map(|x| x.5.v_std * x.5.v_std).sum::<f64>() * var_factor)
                .sqrt()
                / nc;
            let se_fano =
                (vec.iter().map(|x| x.5.fano_std * x.5.fano_std).sum::<f64>() * var_factor).sqrt()
                    / nc;
            let se_f15 =
                (vec.iter().map(|x| x.5.f15_std * x.5.f15_std).sum::<f64>() * var_factor).sqrt()
                    / nc;
            let se_ker = (vec
                .iter()
                .map(|x| x.5.p_ker * (1.0 - x.5.p_ker))
                .sum::<f64>()
                * var_factor)
                .sqrt()
                / nc;

            let z_v = if se_v > 1e-6 {
                (real_v - null_v) / se_v
            } else {
                0.0
            };
            let z_fano = if se_fano > 1e-6 {
                (real_fano - null_fano) / se_fano
            } else {
                0.0
            };
            let z_f15 = if se_f15 > 1e-6 {
                (real_f15 - null_f15) / se_f15
            } else {
                0.0
            };
            let z_ker = if se_ker > 1e-6 {
                (real_ker - null_ker) / se_ker
            } else {
                0.0
            };

            max_abs_z_vcore = max_abs_z_vcore.max(z_v.abs());
            max_abs_z_fano = max_abs_z_fano.max(z_fano.abs());
            max_abs_z_f15 = max_abs_z_f15.max(z_f15.abs());
            max_abs_z_ker = max_abs_z_ker.max(z_ker.abs());

            if (r - 0.95).abs() < 1e-9 {
                if k == 3 {
                    k3_real_v95 = real_v;
                } else {
                    k4_real_v95 = real_v;
                }
            }
            if (r - 1.00).abs() < 1e-9 {
                if k == 3 {
                    k3_real_v100 = real_v;
                } else {
                    k4_real_v100 = real_v;
                }
            }

            real_ker_curve.push(real_ker);
            null_ker_curve.push(null_ker);

            p3_summary_rows_json.push(format!(
                "{{\"k\":{k},\"r\":{r:.4},\"real_v_core\":{real_v:.6},\"null_v_core\":{null_v:.6},\"z_v_core\":{z_v:.3},\
\"real_e_core\":{real_e:.6},\"null_e_core\":{null_e:.6},\
\"real_p_ker\":{real_ker:.6},\"null_p_ker\":{null_ker:.6},\"z_p_ker\":{z_ker:.3},\
\"real_fano\":{real_fano:.6},\"null_fano\":{null_fano:.6},\"z_fano\":{z_fano:.3},\
\"real_f15\":{real_f15:.6},\"null_f15\":{null_f15:.6},\"z_f15\":{z_f15:.3}}}"
            ));
        }
        if k == 3 {
            k3_emp_c_star = interpolate_crossing(&p3_ratios, &real_ker_curve, 0.50);
            k3_null_c_star = interpolate_crossing(&p3_ratios, &null_ker_curve, 0.50);
        } else {
            k4_emp_c_star = interpolate_crossing(&p3_ratios, &real_ker_curve, 0.50);
            k4_null_c_star = interpolate_crossing(&p3_ratios, &null_ker_curve, 0.50);
        }
    }

    // Per-|B| summary at r = 0.95 and r = 1.00
    let mut p3_by_fb_json = Vec::new();
    let ri_95 = p3_ratios.iter().position(|&x| (x - 0.95).abs() < 1e-9).unwrap();
    let ri_100 = p3_ratios.iter().position(|&x| (x - 1.00).abs() < 1e-9).unwrap();
    for &k in &[3usize, 4] {
        for &nb in &[64usize, 128, 256] {
            let v95 = &p3_obs_by_nb[&(k, nb, ri_95)];
            let v100 = &p3_obs_by_nb[&(k, nb, ri_100)];
            let nm95 = null_table[&(k, nb, ri_95)];
            let nm100 = null_table[&(k, nb, ri_100)];
            let rv95 = v95.iter().map(|x| x.0).sum::<f64>() / v95.len() as f64;
            let rk95 = v95.iter().map(|x| x.2).sum::<f64>() / v95.len() as f64;
            let rv100 = v100.iter().map(|x| x.0).sum::<f64>() / v100.len() as f64;
            let rk100 = v100.iter().map(|x| x.2).sum::<f64>() / v100.len() as f64;
            p3_by_fb_json.push(format!(
                "{{\"k\":{k},\"fb_size\":{nb},\"curves\":{},\
\"real_v_core_r095\":{rv95:.5},\"null_v_core_r095\":{:.5},\
\"real_p_ker_r095\":{rk95:.5},\"null_p_ker_r095\":{:.5},\
\"real_v_core_r100\":{rv100:.5},\"null_v_core_r100\":{:.5},\
\"real_p_ker_r100\":{rk100:.5},\"null_p_ker_r100\":{:.5}}}",
                v95.len(),
                nm95.v_mean,
                nm95.p_ker,
                nm100.v_mean,
                nm100.p_ker
            ));
        }
    }
    let p3_wall_ms = t_p3.elapsed().as_secs_f64() * 1000.0;

    // =========================================================================
    // PANEL 4: End-to-End Live ECDLP Benchmarks (28 Curves, 12b..18b)
    // =========================================================================
    let t_p4 = Instant::now();
    let mut rng_s4 = SplitMix64::new(s_e2e_s4);
    let mut rng_s3 = SplitMix64::new(s_e2e_s3);
    let mut rng_rho = SplitMix64::new(s_e2e_rho);

    let mut p4_rows_json = Vec::new();
    let mut xs_logn = Vec::with_capacity(curves.len());
    let mut y_s4_ops30 = Vec::with_capacity(curves.len());
    let mut y_s3_ops30 = Vec::with_capacity(curves.len());
    let mut y_rho_ops30 = Vec::with_capacity(curves.len());
    let mut y_s4_wall = Vec::with_capacity(curves.len());
    let mut y_s3_wall = Vec::with_capacity(curves.len());
    let mut y_rho_wall = Vec::with_capacity(curves.len());

    let mut s4_verified = 0usize;
    let mut s3_verified = 0usize;
    let mut rho_verified = 0usize;
    let mut rho_total = 0usize;
    let mut s4_loses_to_rho = 0usize;
    let mut s3_loses_to_rho = 0usize;
    let mut max_rho_bytes = 0usize;

    let mut r_solve_s4_list = Vec::with_capacity(curves.len());
    let mut r_full_s4_list = Vec::with_capacity(curves.len());
    let mut core_v_s4_list = Vec::with_capacity(curves.len());
    let mut la_share_s4_list = Vec::with_capacity(curves.len());

    let mut b18_s4_ops = Vec::new();
    let mut b18_s3_ops = Vec::new();
    let mut b18_rho_ops = Vec::new();
    let mut b18_s4_wall = Vec::new();
    let mut b18_s3_wall = Vec::new();
    let mut b18_rho_wall = Vec::new();
    let mut b18_s4_ram = Vec::new();
    let mut b18_s3_ram = Vec::new();

    for (ci, curve) in curves.iter().enumerate() {
        let bits = curve_bits[ci];
        let q = targets[ci];
        let k_sec = k_secrets[ci];
        let fb_ic = ((1.25 * (curve.p as f64).cbrt()).ceil() as usize).max(14);

        let res_s4 = solve_ecdlp_s4_ic_m3(curve, q, fb_ic, &mut rng_s4);
        assert!(res_s4.verified && res_s4.k_rec == k_sec);
        s4_verified += 1;

        let res_s3 = solve_ecdlp_s3_ic_m2(curve, q, fb_ic, &mut rng_s3);
        assert!(res_s3.verified && res_s3.k_rec == k_sec);
        s3_verified += 1;

        // 4 cold rho targets per curve (primary + 3 fresh cold targets)
        let mut rho_ops_sum = 0.0;
        let mut rho_wall_sum = 0.0;
        let mut rho_steps_sum = 0.0;
        for t_idx in 0..4 {
            let (tk, tq) = if t_idx == 0 {
                (k_sec, q)
            } else {
                let k2 = rng_rho.next_u64_range(2, curve.order - 1);
                (k2, curve.scalar_mul(curve.g, k2))
            };
            let rr = solve_ecdlp_pollard_rho_w16_neg(curve, tq, &mut rng_rho);
            assert!(rr.verified && rr.k_rec == tk);
            rho_verified += 1;
            rho_total += 1;
            max_rho_bytes = max_rho_bytes.max(rr.peak_bytes);
            rho_ops_sum += rr.ops.ops30() as f64;
            rho_wall_sum += rr.wall_ms;
            rho_steps_sum += rr.steps as f64;
        }
        let rho_ops_mean = rho_ops_sum / 4.0;
        let rho_wall_mean = rho_wall_sum / 4.0;
        let rho_steps_mean = rho_steps_sum / 4.0;

        if (res_s4.total_ops.ops30() as f64) > rho_ops_mean {
            s4_loses_to_rho += 1;
        }
        if (res_s3.total_ops.ops30() as f64) > rho_ops_mean {
            s3_loses_to_rho += 1;
        }

        xs_logn.push((curve.order as f64).log2());
        y_s4_ops30.push((res_s4.total_ops.ops30() as f64).log2());
        y_s3_ops30.push((res_s3.total_ops.ops30() as f64).log2());
        y_rho_ops30.push(rho_ops_mean.log2());
        y_s4_wall.push(res_s4.wall_ms.max(1e-4).log2());
        y_s3_wall.push(res_s3.wall_ms.max(1e-4).log2());
        y_rho_wall.push(rho_wall_mean.max(1e-4).log2());

        r_solve_s4_list.push(res_s4.r_solve);
        r_full_s4_list.push(res_s4.r_full);
        core_v_s4_list.push(res_s4.core_v_frac_at_solve);
        let la_share = res_s4.la_ops.ops30() as f64 / res_s4.total_ops.ops30().max(1) as f64;
        la_share_s4_list.push(la_share);

        if bits == 18 {
            b18_s4_ops.push(res_s4.total_ops.ops30() as f64);
            b18_s3_ops.push(res_s3.total_ops.ops30() as f64);
            b18_rho_ops.push(rho_ops_mean);
            b18_s4_wall.push(res_s4.wall_ms);
            b18_s3_wall.push(res_s3.wall_ms);
            b18_rho_wall.push(rho_wall_mean);
            b18_s4_ram.push(res_s4.peak_bytes as f64);
            b18_s3_ram.push(res_s3.peak_bytes as f64);
        }

        p4_rows_json.push(format!(
            "{{\"idx\":{ci},\"bits\":{bits},\"p\":{},\"order\":{},\"fb_ic\":{fb_ic},\
\"s4_r_solve\":{:.5},\"s4_r_full\":{:.5},\"s4_core_v_frac\":{:.5},\"s4_core_e_frac\":{:.5},\
\"s4_harvest_ops30\":{},\"s4_la_ops30\":{},\"s4_total_ops30\":{},\"s4_wall_ms\":{:.4},\"s4_peak_bytes\":{},\
\"s3_r_solve\":{:.5},\"s3_core_v_frac\":{:.5},\"s3_harvest_ops30\":{},\"s3_la_ops30\":{},\"s3_total_ops30\":{},\"s3_wall_ms\":{:.4},\"s3_peak_bytes\":{},\
\"rho_ops30_mean\":{rho_ops_mean:.2},\"rho_steps_mean\":{rho_steps_mean:.2},\"rho_wall_ms_mean\":{rho_wall_mean:.4},\"rho_peak_bytes\":{max_rho_bytes}}}",
            curve.p,
            curve.order,
            res_s4.r_solve,
            res_s4.r_full,
            res_s4.core_v_frac_at_solve,
            res_s4.core_e_frac_at_solve,
            res_s4.harvest_ops.ops30(),
            res_s4.la_ops.ops30(),
            res_s4.total_ops.ops30(),
            res_s4.wall_ms,
            res_s4.peak_bytes,
            res_s3.r_solve,
            res_s3.core_v_frac_at_solve,
            res_s3.harvest_ops.ops30(),
            res_s3.la_ops.ops30(),
            res_s3.total_ops.ops30(),
            res_s3.wall_ms,
            res_s3.peak_bytes
        ));
    }
    let p4_wall_ms = t_p4.elapsed().as_secs_f64() * 1000.0;

    // t_{0.975, df=26} = 2.0555
    let t_crit = 2.0555;
    let ols_s4_ops = ols_fit(&xs_logn, &y_s4_ops30, t_crit);
    let ols_s3_ops = ols_fit(&xs_logn, &y_s3_ops30, t_crit);
    let ols_rho_ops = ols_fit(&xs_logn, &y_rho_ops30, t_crit);
    let ols_s4_wall = ols_fit(&xs_logn, &y_s4_wall, t_crit);
    let ols_s3_wall = ols_fit(&xs_logn, &y_s3_wall, t_crit);
    let ols_rho_wall = ols_fit(&xs_logn, &y_rho_wall, t_crit);

    let (mean_r_solve_s4, std_r_solve_s4) = mean_std(&r_solve_s4_list);
    let (mean_r_full_s4, std_r_full_s4) = mean_std(&r_full_s4_list);
    let (mean_core_v_s4, _) = mean_std(&core_v_s4_list);
    let (mean_la_share_s4, _) = mean_std(&la_share_s4_list);

    let (b18_s4_ops_m, _) = mean_std(&b18_s4_ops);
    let (b18_s3_ops_m, _) = mean_std(&b18_s3_ops);
    let (b18_rho_ops_m, _) = mean_std(&b18_rho_ops);
    let (b18_s4_wall_m, _) = mean_std(&b18_s4_wall);
    let (b18_s3_wall_m, _) = mean_std(&b18_s3_wall);
    let (b18_rho_wall_m, _) = mean_std(&b18_rho_wall);
    let (b18_s4_ram_m, _) = mean_std(&b18_s4_ram);
    let (b18_s3_ram_m, _) = mean_std(&b18_s3_ram);

    let fmt_ols = |f: prime_hypergraph_molloy_xorsat::OlsFit| {
        format!(
            "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci95_lo\":{:.6},\"ci95_hi\":{:.6}}}",
            f.slope, f.intercept, f.r2, f.ci95_lo, f.ci95_hi
        )
    };

    let total_wall_ms = t_total.elapsed().as_secs_f64() * 1000.0;

    let out_json = format!(
        "{{\n\
  \"study_id\": \"PRIME-HYPERGRAPH-K3-K4-MOLLOY-XORSAT-RANK-SEMAEV-20261225\",\n\
  \"total_wall_ms\": {total_wall_ms:.3},\n\
  \"panel1_summary\": {{\n\
    \"wall_ms\": {p1_wall_ms:.3},\n\
    \"full_vs_core_checks\": {full_vs_core_checks},\n\
    \"full_vs_core_mismatches\": {full_vs_core_mismatches},\n\
    \"empty_core_nonzero_ker\": {empty_core_nonzero_ker},\n\
    \"landmarks\": [\n      {}\n    ]\n\
  }},\n\
  \"panel1_rows\": [\n    {}\n  ],\n\
  \"panel2_summary\": {{\n\
    \"wall_ms\": {p2_wall_ms:.3},\n\
    \"min_z_f15_r035\": {p2_min_z_f15_r035:.3},\n\
    \"min_z_vcore_r035\": {p2_min_z_vcore_r035:.3},\n\
    \"min_planted_ker_rate_r035\": {p2_min_ker_rate_r035:.6},\n\
    \"max_null_ker_rate_r035\": {p2_max_null_ker_rate_r035:.6}\n\
  }},\n\
  \"panel2_rows\": [\n    {}\n  ],\n\
  \"panel3_summary\": {{\n\
    \"wall_ms\": {p3_wall_ms:.3},\n\
    \"total_curves\": {},\n\
    \"total_k3_rels_verified\": {total_k3_rels_verified},\n\
    \"total_k4_rels_verified\": {total_k4_rels_verified},\n\
    \"early_ker_k3_le_080\": {early_ker_k3_le_080},\n\
    \"early_ker_k4_le_090\": {early_ker_k4_le_090},\n\
    \"max_abs_z_vcore\": {max_abs_z_vcore:.4},\n\
    \"max_abs_z_ker\": {max_abs_z_ker:.4},\n\
    \"max_abs_z_fano\": {max_abs_z_fano:.4},\n\
    \"max_abs_z_f15\": {max_abs_z_f15:.4},\n\
    \"k3_real_v_core_r095\": {k3_real_v95:.5},\n\
    \"k3_real_v_core_r100\": {k3_real_v100:.5},\n\
    \"k4_real_v_core_r095\": {k4_real_v95:.5},\n\
    \"k4_real_v_core_r100\": {k4_real_v100:.5},\n\
    \"k3_emp_c_star\": {k3_emp_c_star:.5},\n\
    \"k3_null_c_star\": {k3_null_c_star:.5},\n\
    \"k4_emp_c_star\": {k4_emp_c_star:.5},\n\
    \"k4_null_c_star\": {k4_null_c_star:.5},\n\
    \"by_fb_size\": [\n      {}\n    ]\n\
  }},\n\
  \"panel3_curves\": [\n    {}\n  ],\n\
  \"panel3_rows\": [\n    {}\n  ],\n\
  \"panel4_summary\": {{\n\
    \"wall_ms\": {p4_wall_ms:.3},\n\
    \"total_curves\": {},\n\
    \"s4_verified\": {s4_verified},\n\
    \"s3_verified\": {s3_verified},\n\
    \"rho_total\": {rho_total},\n\
    \"rho_verified\": {rho_verified},\n\
    \"s4_loses_to_rho\": {s4_loses_to_rho},\n\
    \"s3_loses_to_rho\": {s3_loses_to_rho},\n\
    \"max_rho_peak_bytes\": {max_rho_bytes},\n\
    \"s4_mean_r_solve\": {mean_r_solve_s4:.5},\n\
    \"s4_std_r_solve\": {std_r_solve_s4:.5},\n\
    \"s4_mean_r_full\": {mean_r_full_s4:.5},\n\
    \"s4_std_r_full\": {std_r_full_s4:.5},\n\
    \"s4_mean_core_v_frac\": {mean_core_v_s4:.5},\n\
    \"s4_mean_la_ops_share\": {mean_la_share_s4:.5},\n\
    \"bits18_s4_ops30_mean\": {b18_s4_ops_m:.2},\n\
    \"bits18_s3_ops30_mean\": {b18_s3_ops_m:.2},\n\
    \"bits18_rho_ops30_mean\": {b18_rho_ops_m:.2},\n\
    \"bits18_s4_vs_rho_ratio\": {:.3},\n\
    \"bits18_s3_vs_rho_ratio\": {:.3},\n\
    \"bits18_s4_wall_ms_mean\": {b18_s4_wall_m:.4},\n\
    \"bits18_s3_wall_ms_mean\": {b18_s3_wall_m:.4},\n\
    \"bits18_rho_wall_ms_mean\": {b18_rho_wall_m:.4},\n\
    \"bits18_s4_peak_bytes_mean\": {b18_s4_ram_m:.1},\n\
    \"bits18_s3_peak_bytes_mean\": {b18_s3_ram_m:.1},\n\
    \"ols_ops30\": {{\n\
      \"s4_ic_m3_mitm\": {},\n\
      \"s3_ic_m2\": {},\n\
      \"pollard_rho_w16_neg\": {}\n\
    }},\n\
    \"ols_wall_ms\": {{\n\
      \"s4_ic_m3_mitm\": {},\n\
      \"s3_ic_m2\": {},\n\
      \"pollard_rho_w16_neg\": {}\n\
    }}\n\
  }},\n\
  \"panel4_rows\": [\n    {}\n  ]\n\
}}\n",
        p1_landmarks_json.join(",\n      "),
        p1_rows_json.join(",\n    "),
        p2_rows_json.join(",\n    "),
        curves.len(),
        p3_by_fb_json.join(",\n      "),
        p3_curves_json.join(",\n    "),
        p3_summary_rows_json.join(",\n    "),
        curves.len(),
        b18_s4_ops_m / b18_rho_ops_m,
        b18_s3_ops_m / b18_rho_ops_m,
        fmt_ols(ols_s4_ops),
        fmt_ols(ols_s3_ops),
        fmt_ols(ols_rho_ops),
        fmt_ols(ols_s4_wall),
        fmt_ols(ols_s3_wall),
        fmt_ols(ols_rho_wall),
        p4_rows_json.join(",\n    ")
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out dir");
    }
    fs::write(&out_path, out_json).expect("write results json");
    eprintln!(
        "Wave 81C complete in {:.2} s (P1={:.2}s, P2={:.2}s, P3={:.2}s, P4={:.2}s) -> {}",
        total_wall_ms / 1000.0,
        p1_wall_ms / 1000.0,
        p2_wall_ms / 1000.0,
        p3_wall_ms / 1000.0,
        p4_wall_ms / 1000.0,
        out_path
    );
}
