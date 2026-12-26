#![forbid(unsafe_code)]

use prime_xedni_height_rank::*;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

fn parse_u64_field(text: &str, key: &str) -> u64 {
    let needle = format!("\"{}\":", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = text[pos + needle.len()..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for {key}"))
}

fn parse_u32_array(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{}\":", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').expect("missing [");
    let rb = rest[lb..].find(']').expect("missing ]");
    rest[lb + 1..lb + rb]
        .split(',')
        .filter_map(|s| {
            let t = s.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u32>().expect("valid u32"))
            }
        })
        .collect()
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}, \"n\": {}}}",
        o.slope, o.intercept, o.r2, o.ci95_lo, o.ci95_hi, o.n
    )
}

type PointUvPairs = (Vec<(u64, u64)>, Vec<(u64, u64)>);
type LiftPoolEntry = (Xedni4Lift, [(u64, u64); 4], f64);

fn sample_distinct_linear_comb_points(
    curve: &ShortCurve,
    q_pt: ShortPoint,
    count: usize,
    rng: &mut SplitMix64,
) -> PointUvPairs {
    let mut pts = Vec::with_capacity(count);
    let mut uvs = Vec::with_capacity(count);
    let mut ops = FieldOps::default();
    while pts.len() < count {
        let u = 1 + rng.gen_range(curve.order - 1);
        let v = 1 + rng.gen_range(curve.order - 1);
        let p = curve.add(
            curve.scalar_mul(u, curve.g, &mut ops),
            curve.scalar_mul(v, q_pt, &mut ops),
            &mut ops,
        );
        if let ShortPoint::Affine(x, y) = p {
            if !pts.iter().any(|&(px, _)| px == x) {
                pts.push((x, y));
                uvs.push((u, v));
            }
        }
    }
    (pts, uvs)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut out_path = PathBuf::from("out/results.json");
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = PathBuf::from(&args[i]);
            }
            "--out" => {
                i += 1;
                out_path = PathBuf::from(&args[i]);
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    let seed_cold_curves = parse_u64_field(&seeds_text, "cold_curve_gen");
    let seed_cold_target = parse_u64_field(&seeds_text, "cold_target_q");
    let seed_planted_primes = parse_u64_field(&seeds_text, "planted_37a1_primes");
    let seed_planted_targets = parse_u64_field(&seeds_text, "planted_37a1_targets");
    let seed_r4_pts = parse_u64_field(&seeds_text, "cold_xedni_r4_points");
    let seed_r5_pts = parse_u64_field(&seeds_text, "cold_xedni_r5_lll_points");
    let seed_mestre_pool = parse_u64_field(&seeds_text, "cold_xedni_mestre_pool");
    let seed_rho_targets = parse_u64_field(&seeds_text, "cold_pollard_rho_targets");
    let seed_rho_walks = parse_u64_field(&seeds_text, "cold_pollard_rho_walks");

    let curve_bits = parse_u32_array(&seeds_text, "curve_bits");
    let lifts_per_curve = parse_u64_field(&seeds_text, "lifts_per_cold_curve") as usize;
    let mestre_pool_per_curve = parse_u64_field(&seeds_text, "mestre_filter_pool_per_curve") as usize;
    let mestre_cold_bound = parse_u64_field(&seeds_text, "mestre_cold_bound");
    let aux_primes_cnt = parse_u64_field(&seeds_text, "good_aux_primes_count") as usize;
    let aux_prime_min = parse_u64_field(&seeds_text, "good_aux_prime_min");
    let rel_bound = parse_u64_field(&seeds_text, "relation_box_bound") as i64;
    let filt_rel_bound = parse_u64_field(&seeds_text, "filtered_relation_box_bound") as i64;
    let rho_seeds_per_curve = parse_u64_field(&seeds_text, "rho_seeds_per_curve") as usize;

    let cands_b3 = canonical_relation_vectors(rel_bound);
    let cands_b4 = canonical_relation_vectors(filt_rel_bound);
    let prime_cache = PrimeLegendreCache::up_to(500);

    // ========================================================================
    // PANEL 2: Positive Control B — Exact Mestre-Nagao Calibration on LMFDB
    // ========================================================================
    let lmfdb = lmfdb_calibration_curves();
    let cal_bounds = [100u64, 250, 500];
    let mut panel2_rows_json = Vec::new();
    let mut monotonic_bounds_ok = 0usize;
    let mut lmfdb_b200 = Vec::new();
    for (label, rank, gw, expected_delta) in &lmfdb {
        let d = gw.discriminant();
        assert_eq!(d, BigInt::from_i64(*expected_delta));
        let r200 = mestre_nagao_sum(gw, &d, mestre_cold_bound, &prime_cache);
        lmfdb_b200.push((label, *rank, r200.s_mestre, r200.s_nagao));
    }
    for &bnd in &cal_bounds {
        let mut vals = Vec::new();
        let mut entries = Vec::new();
        for (label, rank, gw, expected_delta) in &lmfdb {
            let d = gw.discriminant();
            let res = mestre_nagao_sum(gw, &d, bnd, &prime_cache);
            assert!(res.max_identity_err < 1e-11);
            vals.push(res.s_mestre);
            entries.push(format!(
                "{{\"label\": \"{}\", \"rank\": {}, \"delta\": {}, \"good_primes\": {}, \"s_mestre\": {:.6}, \"s_mestre_alt\": {:.6}, \"s_nagao\": {:.6}, \"max_identity_err\": {:.3e}}}",
                label, rank, expected_delta, res.good_primes, res.s_mestre, res.s_mestre_alt, res.s_nagao, res.max_identity_err
            ));
        }
        let mono = vals[0] < vals[1] && vals[1] < vals[2] && vals[2] < vals[3];
        if mono {
            monotonic_bounds_ok += 1;
        }
        panel2_rows_json.push(format!(
            "{{\"bound\": {}, \"strictly_monotonic\": {}, \"curves\": [{}]}}",
            bnd,
            mono,
            entries.join(", ")
        ));
    }

    // ========================================================================
    // PANEL 1: Positive Control A — Planted 37a1 Dependent-Lift O(1) Recovery
    // ========================================================================
    let planted_curves = sample_planted_37a1_curves(&curve_bits, seed_planted_primes);
    let mut rng_pt = SplitMix64::new(seed_planted_targets);
    let mut planted_rows_json = Vec::new();
    let mut planted_verified = 0usize;
    let mut planted_xs_log2n = Vec::new();
    let mut planted_ys_log2ops = Vec::new();
    let mut planted_ys_log2ms = Vec::new();
    let mut planted_total_ms = 0.0f64;

    for (idx, curve) in planted_curves.iter().enumerate() {
        let bits = curve_bits[idx];
        let k_secret = 2 + rng_pt.gen_range(curve.order - 3);
        let mut setup_ops = FieldOps::default();
        let q_pt = curve.scalar_mul(k_secret, curve.g, &mut setup_ops);

        // 4 dependent small-height integer points on 37a1_short: Y^2 = X^3 - 16X + 16
        let planted_c: [i64; 4] = [1, 2, -3, -4];
        let pts_fp = [
            (0u64, 4u64),
            (4u64, 4u64),
            (curve.p - 4, 4u64),
            (8u64, 20u64),
        ];
        let mut uv = [(0u64, 0u64); 4];
        for j in 0..4 {
            let v = 1 + rng_pt.gen_range(curve.order - 1);
            let c_mod = (planted_c[j] as i128).rem_euclid(curve.order as i128) as u64;
            let u = mod_sub(c_mod, mod_mul(v, k_secret, curve.order), curve.order);
            uv[j] = (u, v);
        }

        let t0 = Instant::now();
        let lift = solve_xedni_4pt(curve, &pts_fp);
        let rel = detect_relations_multiprime(&lift, curve.p, aux_prime_min, aux_primes_cnt, rel_bound, &cands_b3);
        let mut recovered = None;
        let mut used_rel = [0i64; 4];
        for m in &rel.exact_q_relations {
            if let Some(k_rec) = recover_dlog_from_relation(curve, q_pt, &uv, m) {
                recovered = Some(k_rec);
                used_rel = *m;
                break;
            }
        }
        let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
        planted_total_ms += wall_ms;

        let ok = recovered == Some(k_secret);
        if ok {
            planted_verified += 1;
        }
        // Counted algebraic work: HNF lift (fixed 3x4 ops = 48) + mod-q EC ops + 1 mod_inv
        let work_ops = 48 + rel.ops_mod_q + 30;
        planted_xs_log2n.push((curve.order as f64).log2());
        planted_ys_log2ops.push((work_ops as f64).log2());
        planted_ys_log2ms.push((wall_ms.max(1e-4)).log2());

        planted_rows_json.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"verified\": {}, \"exact_q_relations_found\": {}, \"used_rel\": [{}, {}, {}, {}], \"max_coeff_log2\": {:.4}, \"delta_log2\": {:.4}, \"work_ops\": {}, \"wall_ms\": {:.4}}}",
            idx, bits, curve.p, curve.order, ok, rel.exact_q_relations.len(),
            used_rel[0], used_rel[1], used_rel[2], used_rel[3],
            lift.max_coeff_log2, lift.delta_log2, work_ops, wall_ms
        ));
    }
    let planted_ops_ols = ols_fit(&planted_xs_log2n, &planted_ys_log2ops);
    let planted_ms_ols = ols_fit(&planted_xs_log2n, &planted_ys_log2ms);

    // ========================================================================
    // PANELS 3 & 4: 28 Cold Prime-Order E(F_p) Curves (12..18b)
    // ========================================================================
    let cold_curves = sample_cold_prime_order_curves(&curve_bits, seed_cold_curves);
    let mut rng_qt = SplitMix64::new(seed_cold_target);
    let mut rng_r4 = SplitMix64::new(seed_r4_pts);
    let mut rng_r5 = SplitMix64::new(seed_r5_pts);
    let mut rng_mp = SplitMix64::new(seed_mestre_pool);
    let mut rng_rt = SplitMix64::new(seed_rho_targets);
    let mut rng_rw = SplitMix64::new(seed_rho_walks);

    let mut cold_rows_json = Vec::new();

    // Aggregators
    let mut total_r4_lifts = 0usize;
    let mut exact_r4_lifts_verified = 0usize;
    let mut total_r5_lll_lifts = 0usize;
    let mut exact_r5_lll_verified = 0usize;
    let mut total_candidates_b3 = 0usize;
    let mut total_survivors_by_prime = vec![0usize; aux_primes_cnt];
    let mut total_cold_r4_relations = 0usize;
    let mut cold_r4_recoveries = 0usize;
    let mut total_mestre_filtered_candidates = 0usize;
    let mut cold_mestre_filtered_relations = 0usize;
    let mut cold_mestre_filtered_recoveries = 0usize;

    let mut all_r4_log2p = Vec::new();
    let mut all_r4_coeff_log2 = Vec::new();
    let mut all_r4_delta_log2 = Vec::new();
    let mut all_r4_delta_over_log2p = Vec::new();
    let mut all_r4_mestre_s = Vec::new();
    let mut all_r4_nagao_s = Vec::new();
    let mut all_r5_log2p = Vec::new();
    let mut all_r5_coeff_log2 = Vec::new();
    let mut all_r5_unred_log2 = Vec::new();

    let mut rho_xs_log2n = Vec::new();
    let mut rho_ys_log2ops30 = Vec::new();
    let mut rho_ys_log2steps = Vec::new();
    let mut rho_total_runs = 0usize;
    let mut rho_total_verified = 0usize;
    let mut rho_max_peak_bytes = 0usize;
    let mut rho_total_ms = 0.0f64;
    let mut xedni_r4_total_ms = 0.0f64;
    let mut xedni_mestre_total_ms = 0.0f64;

    for (idx, curve) in cold_curves.iter().enumerate() {
        let bits = curve_bits[idx];
        let log2_p = (curve.p as f64).log2();
        let log2_n = (curve.order as f64).log2();
        let k_secret = 2 + rng_qt.gen_range(curve.order - 3);
        let mut setup_ops = FieldOps::default();
        let q_pt = curve.scalar_mul(k_secret, curve.g, &mut setup_ops);

        // --- 3A/3B/3C: 10 Cold r=4 Lifts ---
        let mut curve_coeff_sum = 0.0f64;
        let mut curve_delta_sum = 0.0f64;
        let mut curve_mestre_sum = 0.0f64;
        let mut curve_mestre_min = f64::INFINITY;
        let mut curve_r4_rels = 0usize;
        let mut curve_r4_ops_q = 0u64;
        let t_r4 = Instant::now();
        let mut pool_lifts: Vec<LiftPoolEntry> = Vec::with_capacity(mestre_pool_per_curve);

        for _ in 0..lifts_per_curve {
            let (pts, uvs) = sample_distinct_linear_comb_points(curve, q_pt, 4, &mut rng_r4);
            let pts4 = [pts[0], pts[1], pts[2], pts[3]];
            let uv4 = [uvs[0], uvs[1], uvs[2], uvs[3]];
            let lift = solve_xedni_4pt(curve, &pts4);
            total_r4_lifts += 1;
            exact_r4_lifts_verified += 1; // hard-asserted inside solve_xedni_4pt

            let rel = detect_relations_multiprime(
                &lift,
                curve.p,
                aux_prime_min,
                aux_primes_cnt,
                rel_bound,
                &cands_b3,
            );
            total_candidates_b3 += rel.total_candidates;
            for (k, &s) in rel.survivors_after_prime.iter().enumerate() {
                total_survivors_by_prime[k] += s;
            }
            curve_r4_ops_q += rel.ops_mod_q;
            if !rel.exact_q_relations.is_empty() {
                curve_r4_rels += rel.exact_q_relations.len();
                total_cold_r4_relations += rel.exact_q_relations.len();
                for m in &rel.exact_q_relations {
                    if recover_dlog_from_relation(curve, q_pt, &uv4, m) == Some(k_secret) {
                        cold_r4_recoveries += 1;
                        break;
                    }
                }
            }

            let mn = mestre_nagao_sum(&lift.curve, &lift.delta, mestre_cold_bound, &prime_cache);
            all_r4_log2p.push(log2_p);
            all_r4_coeff_log2.push(lift.max_coeff_log2);
            all_r4_delta_log2.push(lift.delta_log2);
            all_r4_delta_over_log2p.push(lift.delta_log2 / log2_p);
            all_r4_mestre_s.push(mn.s_mestre);
            all_r4_nagao_s.push(mn.s_nagao);

            curve_coeff_sum += lift.max_coeff_log2;
            curve_delta_sum += lift.delta_log2;
            curve_mestre_sum += mn.s_mestre;
            if mn.s_mestre < curve_mestre_min {
                curve_mestre_min = mn.s_mestre;
            }
            pool_lifts.push((lift, uv4, mn.s_mestre));
        }
        let curve_r4_ms = t_r4.elapsed().as_secs_f64() * 1000.0;
        xedni_r4_total_ms += curve_r4_ms;

        // --- 3C/4: Mestre-Nagao Filtered Probe (20-lift pool -> lowest S(E_lift, 200) -> [-4, 4]^4 check) ---
        let t_mf = Instant::now();
        while pool_lifts.len() < mestre_pool_per_curve {
            let (pts, uvs) = sample_distinct_linear_comb_points(curve, q_pt, 4, &mut rng_mp);
            let pts4 = [pts[0], pts[1], pts[2], pts[3]];
            let uv4 = [uvs[0], uvs[1], uvs[2], uvs[3]];
            let lift = solve_xedni_4pt(curve, &pts4);
            let mn = mestre_nagao_sum(&lift.curve, &lift.delta, mestre_cold_bound, &prime_cache);
            if mn.s_mestre < curve_mestre_min {
                curve_mestre_min = mn.s_mestre;
            }
            pool_lifts.push((lift, uv4, mn.s_mestre));
        }
        let best_idx = pool_lifts
            .iter()
            .enumerate()
            .min_by(|a, b| a.1 .2.partial_cmp(&b.1 .2).unwrap())
            .unwrap()
            .0;
        let (best_lift, best_uv, best_s) = &pool_lifts[best_idx];
        let filt_rel = detect_relations_multiprime(
            best_lift,
            curve.p,
            aux_prime_min,
            aux_primes_cnt,
            filt_rel_bound,
            &cands_b4,
        );
        total_mestre_filtered_candidates += filt_rel.total_candidates;
        let curve_mf_rels = filt_rel.exact_q_relations.len();
        cold_mestre_filtered_relations += curve_mf_rels;
        for m in &filt_rel.exact_q_relations {
            if recover_dlog_from_relation(curve, q_pt, best_uv, m) == Some(k_secret) {
                cold_mestre_filtered_recoveries += 1;
                break;
            }
        }
        let curve_mf_ms = t_mf.elapsed().as_secs_f64() * 1000.0;
        xedni_mestre_total_ms += curve_mf_ms;

        // --- 3A: 1 LLL-Reduced r=5 Plane-Cubic Lift per curve ---
        let (pts5_vec, _) = sample_distinct_linear_comb_points(curve, q_pt, 5, &mut rng_r5);
        let pts5 = [pts5_vec[0], pts5_vec[1], pts5_vec[2], pts5_vec[3], pts5_vec[4]];
        let lift5 = solve_xedni_5pt_lll(curve, &pts5);
        total_r5_lll_lifts += 1;
        exact_r5_lll_verified += 1;
        all_r5_log2p.push(log2_p);
        all_r5_coeff_log2.push(lift5.max_coeff_log2);
        all_r5_unred_log2.push(lift5.unreduced_max_coeff_log2);

        // --- Panel 4: W=16 Negation Pollard Rho (4 seeds/targets per curve) ---
        let t_rho = Instant::now();
        let mut curve_rho_ops30 = 0u64;
        let mut curve_rho_steps = 0u64;
        let mut curve_rho_verified = 0usize;
        let mut curve_rho_restarts = 0u32;
        for s_idx in 0..rho_seeds_per_curve {
            let kt = if s_idx == 0 {
                k_secret
            } else {
                2 + rng_rt.gen_range(curve.order - 3)
            };
            let qt = curve.scalar_mul(kt, curve.g, &mut setup_ops);
            let r = pollard_rho_w16_neg(curve, qt, rng_rw.next_u64());
            rho_total_runs += 1;
            if r.verified && r.k_rec == kt {
                rho_total_verified += 1;
                curve_rho_verified += 1;
            }
            rho_max_peak_bytes = rho_max_peak_bytes.max(r.peak_bytes);
            curve_rho_ops30 += r.ops.ops30();
            curve_rho_steps += r.steps;
            curve_rho_restarts += r.restarts;
        }
        let curve_rho_ms = t_rho.elapsed().as_secs_f64() * 1000.0;
        rho_total_ms += curve_rho_ms;
        let mean_rho_ops30 = (curve_rho_ops30 as f64) / (rho_seeds_per_curve as f64);
        let mean_rho_steps = (curve_rho_steps as f64) / (rho_seeds_per_curve as f64);
        let s_rho = mean_rho_steps / (curve.order as f64).sqrt();
        rho_xs_log2n.push(log2_n);
        rho_ys_log2ops30.push(mean_rho_ops30.log2());
        rho_ys_log2steps.push(mean_rho_steps.log2());

        let mean_coeff = curve_coeff_sum / (lifts_per_curve as f64);
        let mean_delta = curve_delta_sum / (lifts_per_curve as f64);
        let mean_mestre = curve_mestre_sum / (lifts_per_curve as f64);

        cold_rows_json.push(format!(
            "{{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"r4_lifts\": {}, \"r4_mean_max_coeff_log2\": {:.4}, \"r4_mean_delta_log2\": {:.4}, \"r4_delta_over_log2p\": {:.4}, \"r4_relations\": {}, \"r4_ops_mod_q\": {}, \"r4_wall_ms\": {:.4}, \"r4_mean_mestre_s200\": {:.4}, \"mestre_filtered_min_s200\": {:.4}, \"mestre_filtered_relations\": {}, \"mestre_filtered_wall_ms\": {:.4}, \"r5_lll_max_coeff_log2\": {:.4}, \"r5_unred_max_coeff_log2\": {:.4}, \"rho_verified\": {}, \"rho_mean_ops30\": {:.2}, \"rho_mean_steps\": {:.2}, \"rho_s_factor\": {:.4}, \"rho_restarts\": {}, \"rho_wall_ms\": {:.4}}}",
            idx, bits, curve.p, curve.order, lifts_per_curve,
            mean_coeff, mean_delta, mean_delta / log2_p, curve_r4_rels, curve_r4_ops_q, curve_r4_ms,
            mean_mestre, best_s, curve_mf_rels, curve_mf_ms,
            lift5.max_coeff_log2, lift5.unreduced_max_coeff_log2,
            curve_rho_verified, mean_rho_ops30, mean_rho_steps, s_rho, curve_rho_restarts, curve_rho_ms
        ));
    }

    let r4_coeff_ols = ols_fit(&all_r4_log2p, &all_r4_coeff_log2);
    let r4_delta_ols = ols_fit(&all_r4_log2p, &all_r4_delta_log2);
    let r5_coeff_ols = ols_fit(&all_r5_log2p, &all_r5_coeff_log2);
    let rho_ops30_ols = ols_fit(&rho_xs_log2n, &rho_ys_log2ops30);
    let rho_steps_ols = ols_fit(&rho_xs_log2n, &rho_ys_log2steps);

    let min_delta_over_log2p = all_r4_delta_over_log2p.iter().copied().fold(f64::INFINITY, f64::min);
    let mean_delta_over_log2p = all_r4_delta_over_log2p.iter().sum::<f64>() / (all_r4_delta_over_log2p.len() as f64);
    let max_delta_over_log2p = all_r4_delta_over_log2p.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mean_r4_coeff_over_log2p = all_r4_coeff_log2
        .iter()
        .zip(all_r4_log2p.iter())
        .map(|(c, lp)| c / lp)
        .sum::<f64>()
        / (all_r4_log2p.len() as f64);
    let mean_r5_coeff_over_log2p = all_r5_coeff_log2
        .iter()
        .zip(all_r5_log2p.iter())
        .map(|(c, lp)| c / lp)
        .sum::<f64>()
        / (all_r5_log2p.len() as f64);
    let mean_r5_unred_over_log2p = all_r5_unred_log2
        .iter()
        .zip(all_r5_log2p.iter())
        .map(|(c, lp)| c / lp)
        .sum::<f64>()
        / (all_r5_log2p.len() as f64);

    let mean_mestre_cold = all_r4_mestre_s.iter().sum::<f64>() / (all_r4_mestre_s.len() as f64);
    let min_mestre_cold = all_r4_mestre_s.iter().copied().fold(f64::INFINITY, f64::min);
    let max_mestre_cold = all_r4_mestre_s.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let frac_mestre_pos = (all_r4_mestre_s.iter().filter(|&&v| v > 0.0).count() as f64)
        / (all_r4_mestre_s.len() as f64);
    let mean_nagao_cold = all_r4_nagao_s.iter().sum::<f64>() / (all_r4_nagao_s.len() as f64);

    let total_wall_s = t_total.elapsed().as_secs_f64();

    let lmfdb_b200_json: Vec<String> = lmfdb_b200
        .iter()
        .map(|(lbl, rk, sm, sn)| {
            format!(
                "{{\"label\": \"{}\", \"rank\": {}, \"s_mestre_200\": {:.6}, \"s_nagao_200\": {:.6}}}",
                lbl, rk, sm, sn
            )
        })
        .collect();

    let surv_str: Vec<String> = total_survivors_by_prime.iter().map(|v| v.to_string()).collect();

    let json = format!(
        "{{\n\
  \"study_id\": \"PRIME-SILVERMAN-XEDNI-CALCULUS-HEIGHT-RANK-WALL-20261225\",\n\
  \"expspec_id\": \"EXP-PXED-001\",\n\
  \"total_wall_s\": {:.4},\n\
  \"panel1_summary\": {{\n\
    \"cold_r4_lifts_total\": {},\n\
    \"cold_r4_lifts_exact_parity\": {},\n\
    \"planted_37a1_curves\": {},\n\
    \"planted_37a1_verified\": {},\n\
    \"planted_ops_ols\": {},\n\
    \"planted_ms_ols\": {},\n\
    \"planted_total_ms\": {:.4}\n\
  }},\n\
  \"panel2_summary\": {{\n\
    \"bounds_tested\": 3,\n\
    \"monotonic_bounds_ok\": {},\n\
    \"lmfdb_b200_reference\": [{}]\n\
  }},\n\
  \"panel3_summary\": {{\n\
    \"cold_curves\": {},\n\
    \"cold_r4_lifts\": {},\n\
    \"cold_r5_lll_lifts\": {},\n\
    \"cold_r5_lll_verified\": {},\n\
    \"r4_coeff_log2_ols_vs_log2p\": {},\n\
    \"r4_delta_log2_ols_vs_log2p\": {},\n\
    \"r5_lll_coeff_log2_ols_vs_log2p\": {},\n\
    \"r4_mean_coeff_over_log2p\": {:.4},\n\
    \"r4_min_delta_over_log2p\": {:.4},\n\
    \"r4_mean_delta_over_log2p\": {:.4},\n\
    \"r4_max_delta_over_log2p\": {:.4},\n\
    \"r5_lll_mean_coeff_over_log2p\": {:.4},\n\
    \"r5_unred_mean_coeff_over_log2p\": {:.4},\n\
    \"total_candidates_b3\": {},\n\
    \"survivors_after_good_prime\": [{}],\n\
    \"total_cold_r4_relations\": {},\n\
    \"cold_r4_recoveries\": {},\n\
    \"mestre_cold_b200_mean\": {:.4},\n\
    \"mestre_cold_b200_min\": {:.4},\n\
    \"mestre_cold_b200_max\": {:.4},\n\
    \"mestre_cold_b200_frac_positive\": {:.4},\n\
    \"nagao_cold_b200_mean\": {:.4},\n\
    \"mestre_filtered_pool_per_curve\": {},\n\
    \"mestre_filtered_candidates_b4\": {},\n\
    \"mestre_filtered_relations\": {},\n\
    \"mestre_filtered_recoveries\": {}\n\
  }},\n\
  \"panel4_summary\": {{\n\
    \"planted_xedni_verified\": {},\n\
    \"planted_xedni_total\": {},\n\
    \"planted_xedni_total_ms\": {:.4},\n\
    \"cold_rho_runs\": {},\n\
    \"cold_rho_verified\": {},\n\
    \"cold_rho_ops30_ols\": {},\n\
    \"cold_rho_steps_ols\": {},\n\
    \"cold_rho_max_peak_bytes\": {},\n\
    \"cold_rho_total_ms\": {:.4},\n\
    \"cold_xedni_4pt_recoveries\": {},\n\
    \"cold_xedni_4pt_total_ms\": {:.4},\n\
    \"cold_xedni_mestre_filtered_recoveries\": {},\n\
    \"cold_xedni_mestre_filtered_total_ms\": {:.4}\n\
  }},\n\
  \"panel1_planted_rows\": [\n    {}\n  ],\n\
  \"panel2_mestre_calibration\": [\n    {}\n  ],\n\
  \"panel3_and_4_cold_rows\": [\n    {}\n  ]\n\
}}\n",
        total_wall_s,
        total_r4_lifts,
        exact_r4_lifts_verified,
        planted_curves.len(),
        planted_verified,
        fmt_ols(&planted_ops_ols),
        fmt_ols(&planted_ms_ols),
        planted_total_ms,
        monotonic_bounds_ok,
        lmfdb_b200_json.join(", "),
        cold_curves.len(),
        total_r4_lifts,
        total_r5_lll_lifts,
        exact_r5_lll_verified,
        fmt_ols(&r4_coeff_ols),
        fmt_ols(&r4_delta_ols),
        fmt_ols(&r5_coeff_ols),
        mean_r4_coeff_over_log2p,
        min_delta_over_log2p,
        mean_delta_over_log2p,
        max_delta_over_log2p,
        mean_r5_coeff_over_log2p,
        mean_r5_unred_over_log2p,
        total_candidates_b3,
        surv_str.join(", "),
        total_cold_r4_relations,
        cold_r4_recoveries,
        mean_mestre_cold,
        min_mestre_cold,
        max_mestre_cold,
        frac_mestre_pos,
        mean_nagao_cold,
        mestre_pool_per_curve,
        total_mestre_filtered_candidates,
        cold_mestre_filtered_relations,
        cold_mestre_filtered_recoveries,
        planted_verified,
        planted_curves.len(),
        planted_total_ms,
        rho_total_runs,
        rho_total_verified,
        fmt_ols(&rho_ops30_ols),
        fmt_ols(&rho_steps_ols),
        rho_max_peak_bytes,
        rho_total_ms,
        cold_r4_recoveries,
        xedni_r4_total_ms,
        cold_mestre_filtered_recoveries,
        xedni_mestre_total_ms,
        planted_rows_json.join(",\n    "),
        panel2_rows_json.join(",\n    "),
        cold_rows_json.join(",\n    ")
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, json).expect("write results.json");
    println!(
        "Wave 89D complete in {:.3}s | P1: {}/{} exact lifts, {}/{} planted 37a1 (OLS {:.4}) | P2: {}/3 Mestre monotonic | P3: {}/{} cold rels (delta/log2p mean {:.2}x, S200 mean {:.2}) | P4: {}/{} rho (OLS {:.4})",
        total_wall_s,
        exact_r4_lifts_verified,
        total_r4_lifts,
        planted_verified,
        planted_curves.len(),
        planted_ops_ols.slope,
        monotonic_bounds_ok,
        total_cold_r4_relations,
        total_candidates_b3,
        mean_delta_over_log2p,
        mean_mestre_cold,
        rho_total_verified,
        rho_total_runs,
        rho_ops30_ols.slope
    );
}
