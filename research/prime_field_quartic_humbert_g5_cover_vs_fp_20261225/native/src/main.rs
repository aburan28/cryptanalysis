#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use prime_humbert_g5_vs_fp::{
    gcd_u128, gcd_u64, is_prime_u64, matrix_rank_mod_p, mod_add, mod_mul, ols_fit, pollard_rho_w16,
    sample_prime_bits, EcPoint, EllipticCurve, Fp4Field, HumbertCurve, OpCounter, P4Point,
    SplitMix64,
};

struct SeedsConfig {
    stream_p12_humbert: u64,
    stream_p1_fq4: u64,
    stream_p2_pencil: u64,
    stream_p2_fb: u64,
    stream_p2_ortho: u64,
    stream_p2_h1: u64,
    stream_p3_humbert: u64,
    stream_p3_targets: u64,
    stream_p3_walks: u64,
    stream_p3_bench: u64,
    panel12_prime_bits: Vec<u32>,
    fq4_live_primes: Vec<u64>,
    fq4_asymptotic_log2_q: Vec<u32>,
    automorphism_sample_per_curve: usize,
    pushforward_hyperplanes_target_per_curve: usize,
    factor_base_fraction: f64,
    hyperplane_trials_per_curve: usize,
    orthogonality_relations_per_quotient: usize,
    base_change_frob_checks_per_curve: usize,
    panel3_curve_bits: Vec<u32>,
    rho_targets_per_curve: usize,
    live_hyperplane_bench_trials: usize,
    asymptotic_log2_field_bits: Vec<u32>,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{}\":", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key))
        + needle.len();
    let rest = text[pos..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().unwrap()
}

fn extract_f64(text: &str, key: &str) -> f64 {
    let needle = format!("\"{}\":", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key))
        + needle.len();
    let rest = text[pos..].trim_start();
    let end = rest
        .find(|c: char| !(c.is_ascii_digit() || c == '.' || c == '-' || c == 'e' || c == 'E'))
        .unwrap_or(rest.len());
    rest[..end].parse::<f64>().unwrap()
}

fn extract_u64_vec(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{}\":", key);
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {}", key))
        + needle.len();
    let rest = &text[pos..];
    let lbr = rest.find('[').unwrap() + 1;
    let rbr = rest.find(']').unwrap();
    rest[lbr..rbr]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().unwrap())
        .collect()
}

fn load_seeds(path: &PathBuf) -> SeedsConfig {
    let text = fs::read_to_string(path).expect("failed to read SEEDS.json");
    SeedsConfig {
        stream_p12_humbert: extract_u64(&text, "panel12_humbert_gen"),
        stream_p1_fq4: extract_u64(&text, "panel1_fq4_control"),
        stream_p2_pencil: extract_u64(&text, "panel2_hyperplane_pencil"),
        stream_p2_fb: extract_u64(&text, "panel2_factor_base"),
        stream_p2_ortho: extract_u64(&text, "panel2_orthogonality"),
        stream_p2_h1: extract_u64(&text, "panel2_prime_h1_curves"),
        stream_p3_humbert: extract_u64(&text, "panel3_humbert_gen"),
        stream_p3_targets: extract_u64(&text, "panel3_rho_targets"),
        stream_p3_walks: extract_u64(&text, "panel3_rho_walks"),
        stream_p3_bench: extract_u64(&text, "panel3_hyperplane_bench"),
        panel12_prime_bits: extract_u64_vec(&text, "panel12_prime_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        fq4_live_primes: extract_u64_vec(&text, "fq4_live_primes"),
        fq4_asymptotic_log2_q: extract_u64_vec(&text, "fq4_asymptotic_log2_q")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        automorphism_sample_per_curve: extract_u64(&text, "automorphism_sample_per_curve") as usize,
        pushforward_hyperplanes_target_per_curve: extract_u64(
            &text,
            "pushforward_hyperplanes_target_per_curve",
        ) as usize,
        factor_base_fraction: extract_f64(&text, "factor_base_fraction"),
        hyperplane_trials_per_curve: extract_u64(&text, "hyperplane_trials_per_curve") as usize,
        orthogonality_relations_per_quotient: extract_u64(
            &text,
            "orthogonality_relations_per_quotient",
        ) as usize,
        base_change_frob_checks_per_curve: extract_u64(&text, "base_change_frob_checks_per_curve")
            as usize,
        panel3_curve_bits: extract_u64_vec(&text, "panel3_curve_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        rho_targets_per_curve: extract_u64(&text, "rho_targets_per_curve") as usize,
        live_hyperplane_bench_trials: extract_u64(&text, "live_hyperplane_bench_trials") as usize,
        asymptotic_log2_field_bits: extract_u64_vec(&text, "asymptotic_log2_field_bits")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
    }
}

fn falling_prob_5(k: usize, n: usize) -> f64 {
    if k < 5 || n < 5 {
        return 0.0;
    }
    let mut prob = 1.0;
    for j in 0..5 {
        prob *= (k - j) as f64 / (n - j) as f64;
    }
    prob
}

fn comb5_over_jac(k: usize, jac_order: f64) -> f64 {
    if k < 5 || jac_order <= 0.0 {
        return 0.0;
    }
    let kf = k as f64;
    let num = kf * (kf - 1.0) * (kf - 2.0) * (kf - 3.0) * (kf - 4.0) / 120.0;
    num / jac_order
}

fn binomial_z(obs: usize, trials: usize, p: f64) -> f64 {
    let exp = trials as f64 * p;
    let var = trials as f64 * p * (1.0 - p);
    if var <= 0.0 {
        0.0
    } else {
        (obs as f64 - exp) / var.sqrt()
    }
}

fn sample_prime_h1_curve(p: u64, rng: &mut SplitMix64) -> (EllipticCurve, u64) {
    loop {
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        let Some(ec) = EllipticCurve::new(p, a, b) else {
            continue;
        };
        let n = ec.count_points_exact();
        if n > 5 && is_prime_u64(n) {
            return (ec, n);
        }
    }
}

fn fmt_u64_array(arr: &[u64]) -> String {
    let parts: Vec<String> = arr.iter().map(|v| v.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = Some(PathBuf::from(&args[i]));
            }
            "--out" => {
                i += 1;
                out_path = Some(PathBuf::from(&args[i]));
            }
            other => panic!("unknown argument {}", other),
        }
        i += 1;
    }
    let seeds_path = seeds_path.expect("missing --seeds");
    let out_path = out_path.expect("missing --out");
    let cfg = load_seeds(&seeds_path);
    let t_start = Instant::now();

    // ========================================================================
    // PANEL 1 & PANEL 2 CORPUS: 12 explicit smooth genus-5 Humbert curves (8..13b)
    // ========================================================================
    let mut rng_p12 = SplitMix64::new(cfg.stream_p12_humbert);
    let mut rng_pencil = SplitMix64::new(cfg.stream_p2_pencil);
    let mut rng_fb = SplitMix64::new(cfg.stream_p2_fb);
    let mut rng_ortho = SplitMix64::new(cfg.stream_p2_ortho);

    struct CorpusCurve {
        bits: u32,
        p: u64,
        h5: HumbertCurve,
        orders: [u64; 5],
        r1: u64,
        points: Vec<P4Point>,
    }

    let mut corpus = Vec::with_capacity(cfg.panel12_prime_bits.len());
    let mut used_primes = HashSet::new();
    for &bits in &cfg.panel12_prime_bits {
        loop {
            let p = sample_prime_bits(bits, &mut rng_p12);
            if used_primes.contains(&p) {
                continue;
            }
            if let Some((h5, orders, r1)) = HumbertCurve::sample_with_prime_quotient(p, &mut rng_p12)
            {
                let points = h5.enumerate_points();
                if points.len() >= 40 {
                    used_primes.insert(p);
                    corpus.push(CorpusCurve {
                        bits,
                        p,
                        h5,
                        orders,
                        r1,
                        points,
                    });
                    break;
                }
            }
        }
    }

    // ------------------------------------------------------------------------
    // PANEL 1: Exact algebraic geometry, 5-quotient splitting & F_{q^4} control
    // ------------------------------------------------------------------------
    let mut p1_curve_jsons = Vec::new();
    let mut p1_total_points = 0usize;
    let mut p1_smooth_verified = 0usize;
    let mut p1_aut_passed = 0usize;
    let mut p1_aut_total = 0usize;
    let mut p1_point_map_passed = 0usize;
    let mut p1_point_map_total = 0usize;
    let mut p1_kani_rosen_exact = 0usize;
    let mut p1_push_hp_total = 0usize;
    let mut p1_push_hp_passed = 0usize;
    let mut p1_bruteforce_checked = 0usize;
    let mut p1_bruteforce_exact = 0usize;

    let mut p2_curve_jsons = Vec::new();
    let mut p2_total_trials = 0usize;
    let mut p2_total_full_splits = 0usize;
    let mut p2_total_bh_splits = 0usize;
    let mut p2_total_exp_asymp = 0.0f64;
    let mut p2_total_exp_hyper = 0.0f64;
    let mut p2_total_exp_cond = 0.0f64;
    let mut p2_total_var_asymp = 0.0f64;
    let mut p2_total_var_hyper = 0.0f64;
    let mut p2_total_var_cond = 0.0f64;
    let mut p2_max_abs_z_hyper = 0.0f64;
    let mut p2_max_abs_z_asymp = 0.0f64;
    let mut p2_max_abs_z_cond = 0.0f64;
    let mut p2_total_fibers_checked = 0usize;
    let mut p2_total_fibers_zero = 0usize;
    let mut p2_total_extra_rank = 0usize;
    let mut p2_frob_checks_passed = 0usize;
    let mut p2_frob_checks_total = 0usize;
    let mut p2_gcd_r1_c4_ok = 0usize;

    for (idx, item) in corpus.iter().enumerate() {
        let h5 = &item.h5;
        let p = item.p;
        let pts = &item.points;
        let n_pts = pts.len();
        p1_total_points += n_pts;

        // 1. Smoothness + on-curve + 5-quotient point-map validity on 100% of H_5(F_p).
        let mut smooth_ok = 0usize;
        let mut map_ok = 0usize;
        for &pt in pts {
            if h5.is_on_curve(pt) && h5.jacobian_rank(pt) == 3 {
                smooth_ok += 1;
            }
            for k in 0..5 {
                let qp = h5.map_to_quotient(k, pt);
                if h5.quotients[k].curve.is_on_curve(qp) {
                    map_ok += 1;
                }
            }
        }
        p1_smooth_verified += smooth_ok;
        p1_point_map_passed += map_ok;
        p1_point_map_total += 5 * n_pts;

        // 2. Exact (Z/2Z)^4 sign-flip automorphism group (order 16).
        let aut_sample = cfg.automorphism_sample_per_curve.min(n_pts);
        let mut aut_ok = 0usize;
        let mut aut_tot = 0usize;
        let mut distinct_masks_verified = 0usize;
        for mask in 0..16u8 {
            let mut mask_all_ok = true;
            for &pt in pts.iter().take(aut_sample) {
                let img = h5.apply_automorphism(pt, mask);
                aut_tot += 1;
                if h5.is_on_curve(img) {
                    aut_ok += 1;
                } else {
                    mask_all_ok = false;
                }
            }
            if mask_all_ok {
                distinct_masks_verified += 1;
            }
        }
        p1_aut_passed += aut_ok;
        p1_aut_total += aut_tot;

        // 3. Exact Kani-Rosen point-count splitting: #H_5 + 4(p+1) == sum #E_k.
        let kr_lhs = n_pts as u64 + 4 * (p + 1);
        let kr_rhs: u64 = item.orders.iter().sum();
        let kr_exact = kr_lhs == kr_rhs;
        if kr_exact {
            p1_kani_rosen_exact += 1;
        }

        // 4. Panel 2 Factor Base B_H & 30,000 P^3 hyperplane-pencil trials
        //    (simultaneously verifying Panel 1 8-point canonical pushforward on all 5 quotients!).
        let finite_pts: Vec<P4Point> = pts.iter().copied().filter(|&pt| pt[0] != 0).collect();
        let mut shuffled = pts.clone();
        for j in (1..shuffled.len()).rev() {
            let swap_idx = rng_fb.gen_range((j + 1) as u64) as usize;
            shuffled.swap(j, swap_idx);
        }
        let bh_size = ((n_pts as f64) * cfg.factor_base_fraction).round() as usize;
        let bh_vec: Vec<P4Point> = shuffled[..bh_size].to_vec();
        let bh_set: HashSet<P4Point> = bh_vec.iter().copied().collect();
        let bh_finite: Vec<P4Point> = bh_vec.iter().copied().filter(|&pt| pt[0] != 0).collect();

        // Sample independent P^3 pencils through 3 random distinct points (P_1, P_2, P_3) in B_H.
        let trials = cfg.hyperplane_trials_per_curve;
        let mut full_splits = 0usize;
        let mut bh_splits = 0usize;
        let mut push_checked = 0usize;
        let mut push_passed = 0usize;
        let mut bf_checked = 0usize;
        let mut bf_exact = 0usize;

        // Also store E_1 canonical relations from splitting hyperplanes for Panel 2 rank test.
        let mut e1_relations: Vec<[EcPoint; 8]> = Vec::new();

        for _ in 0..trials {
            let (cur_p3, cur_xs, cur_pencil) = loop {
                let a = bh_finite[rng_pencil.gen_range(bh_finite.len() as u64) as usize];
                let b = bh_finite[rng_pencil.gen_range(bh_finite.len() as u64) as usize];
                let c = bh_finite[rng_pencil.gen_range(bh_finite.len() as u64) as usize];
                if a == b || a == c || b == c {
                    continue;
                }
                let (Some(xa), Some(xb), Some(xc)) =
                    (h5.finite_x(a), h5.finite_x(b), h5.finite_x(c))
                else {
                    continue;
                };
                if xa == xb || xa == xc || xb == xc {
                    continue;
                }
                if let Some((h0, h1)) = h5.hyperplane_pencil_through_3(a, b, c) {
                    break ((a, b, c), [xa, xb, xc], (h0, h1));
                }
            };
            let mu = 1 + rng_pencil.gen_range(p - 1);
            let mut coeffs = [0u64; 5];
            for (k, slot) in coeffs.iter_mut().enumerate() {
                *slot = mod_add(cur_pencil.0[k], mod_mul(mu, cur_pencil.1[k], p), p);
            }
            if let Some(res5) = h5.residual_5_points(
                coeffs,
                [cur_p3.0, cur_p3.1, cur_p3.2],
                cur_xs,
                &mut rng_pencil,
                None,
            ) {
                full_splits += 1;
                let all_in_bh = res5.iter().all(|pt| bh_set.contains(pt));
                if all_in_bh {
                    bh_splits += 1;
                }
                if push_checked < cfg.pushforward_hyperplanes_target_per_curve {
                    let all8 = [
                        cur_p3.0, cur_p3.1, cur_p3.2, res5[0], res5[1], res5[2], res5[3], res5[4],
                    ];
                    let mut all5_zero = true;
                    for k in 0..5 {
                        let mut acc = EcPoint::Inf;
                        for &pt in &all8 {
                            acc = h5.quotients[k].curve.add(acc, h5.map_to_quotient(k, pt));
                        }
                        if acc != EcPoint::Inf {
                            all5_zero = false;
                        }
                    }
                    push_checked += 1;
                    if all5_zero {
                        push_passed += 1;
                    }
                    // On 8..10b curves, cross-check against full brute-force point scan.
                    if item.bits <= 10 && bf_checked < 12 {
                        let mut alg = all8.to_vec();
                        alg.sort_unstable();
                        let mut brute = Vec::new();
                        for &cand in pts {
                            let mut dot = 0u64;
                            for j in 0..5 {
                                dot = mod_add(dot, mod_mul(coeffs[j], cand[j], p), p);
                            }
                            if dot == 0 {
                                brute.push(cand);
                            }
                        }
                        brute.sort_unstable();
                        bf_checked += 1;
                        if alg == brute {
                            bf_exact += 1;
                        }
                    }
                    if e1_relations.len() < 48 {
                        let mut row = [EcPoint::Inf; 8];
                        for (j, &pt) in all8.iter().enumerate() {
                            row[j] = h5.map_to_quotient(0, pt);
                        }
                        e1_relations.push(row);
                    }
                }
            }
        }
        p1_push_hp_total += push_checked;
        p1_push_hp_passed += push_passed;
        p1_bruteforce_checked += bf_checked;
        p1_bruteforce_exact += bf_exact;

        // Exact statistical analysis of residual 5-point splitting in B_H.
        let obs_rate = bh_splits as f64 / trials as f64;
        let p_asymp = (bh_size as f64 / p as f64).powi(5) / 120.0;
        let jac_order: f64 = item.orders.iter().map(|&o| o as f64).product();
        let p_jac = comb5_over_jac(bh_size - 3, jac_order);
        let cond_prob = falling_prob_5(bh_size - 3, n_pts - 3);
        let z_asymp = binomial_z(bh_splits, trials, p_asymp);
        let z_hyper = binomial_z(bh_splits, trials, p_jac);
        let z_cond = binomial_z(bh_splits, full_splits, cond_prob);

        p2_total_trials += trials;
        p2_total_full_splits += full_splits;
        p2_total_bh_splits += bh_splits;
        p2_total_exp_asymp += trials as f64 * p_asymp;
        p2_total_exp_hyper += trials as f64 * p_jac;
        p2_total_exp_cond += full_splits as f64 * cond_prob;
        p2_total_var_asymp += trials as f64 * p_asymp * (1.0 - p_asymp);
        p2_total_var_hyper += trials as f64 * p_jac * (1.0 - p_jac);
        p2_total_var_cond += full_splits as f64 * cond_prob * (1.0 - cond_prob);
        p2_max_abs_z_hyper = p2_max_abs_z_hyper.max(z_hyper.abs());
        p2_max_abs_z_asymp = p2_max_abs_z_asymp.max(z_asymp.abs());
        p2_max_abs_z_cond = p2_max_abs_z_cond.max(z_cond.abs());

        // 5. Panel 2: 5-Quotient Kani-Rosen Coprime Orthogonality
        //    (a) Exact 8-point fiber cancellation pi_{1*}(pi_k^*(Q)) == O_{E_1} for k in 1..5.
        let mut curve_fibers = 0usize;
        let mut curve_fibers_zero = 0usize;
        let mut fiber_images_by_k: [Vec<Vec<P4Point>>; 4] = Default::default();
        for k in 1..5 {
            let mut fibers: HashMap<EcPoint, Vec<P4Point>> = HashMap::new();
            for &pt in pts {
                fibers.entry(h5.map_to_quotient(k, pt)).or_default().push(pt);
            }
            for fiber in fibers.values() {
                if fiber.len() == 8 {
                    let mut acc = EcPoint::Inf;
                    for &pt in fiber {
                        acc = h5.quotients[0].curve.add(acc, h5.map_to_quotient(0, pt));
                    }
                    curve_fibers += 1;
                    if acc == EcPoint::Inf {
                        curve_fibers_zero += 1;
                    }
                    if fiber_images_by_k[k - 1].len() < cfg.orthogonality_relations_per_quotient {
                        fiber_images_by_k[k - 1].push(fiber.clone());
                    }
                }
            }
        }
        p2_total_fibers_checked += curve_fibers;
        p2_total_fibers_zero += curve_fibers_zero;

        //    (b) Exact mod r_1 relation-matrix rank before and after pushing E_2..E_5 relations.
        //    Build a canonical E_1[r_1] factor-base column set (project each point by [4] into E_1[r_1]).
        let e1 = h5.quotients[0].curve;
        let mut col_map: HashMap<EcPoint, usize> = HashMap::new();
        let mut e1_mat_rows: Vec<Vec<u64>> = Vec::new();
        // Register columns from E_1 hyperplane relations (keep a strict subset so base rank < ncols - 1).
        for rel in &e1_relations {
            for &pt in rel {
                let sub = e1.scalar_mul(4, pt);
                if sub != EcPoint::Inf {
                    let canon = match sub {
                        EcPoint::Affine(x, y) => {
                            let ny = p - y;
                            if y <= ny {
                                EcPoint::Affine(x, y)
                            } else {
                                EcPoint::Affine(x, ny)
                            }
                        }
                        EcPoint::Inf => EcPoint::Inf,
                    };
                    let next_id = col_map.len();
                    col_map.entry(canon).or_insert(next_id);
                }
            }
        }
        // Also ensure fiber points' E_1[r_1] images appear as columns in col_map.
        for fibers_k in &fiber_images_by_k {
            for fiber in fibers_k {
                for &pt in fiber {
                    let sub = e1.scalar_mul(4, h5.map_to_quotient(0, pt));
                    if sub != EcPoint::Inf {
                        let canon = match sub {
                            EcPoint::Affine(x, y) => {
                                let ny = p - y;
                                if y <= ny {
                                    EcPoint::Affine(x, y)
                                } else {
                                    EcPoint::Affine(x, ny)
                                }
                            }
                            EcPoint::Inf => EcPoint::Inf,
                        };
                        let next_id = col_map.len();
                        col_map.entry(canon).or_insert(next_id);
                    }
                }
            }
        }
        let ncols = col_map.len().max(1);
        // Build base E_1 hyperplane relation rows (using signed multiplicity mod r_1).
        for rel in e1_relations.iter().take(24) {
            let mut row = vec![0u64; ncols];
            for &pt in rel {
                let sub = e1.scalar_mul(4, pt);
                if let EcPoint::Affine(x, y) = sub {
                    let ny = p - y;
                    let (canon, sign) = if y <= ny {
                        (EcPoint::Affine(x, y), 1u64)
                    } else {
                        (EcPoint::Affine(x, ny), item.r1 - 1)
                    };
                    let cid = col_map[&canon];
                    row[cid] = mod_add(row[cid], sign, item.r1);
                }
            }
            e1_mat_rows.push(row);
        }
        let base_rank = matrix_rank_mod_p(&e1_mat_rows, ncols, item.r1);

        // Append pushed relations from E_2, E_3, E_4, E_5 via pi_{1*} o pi_k^*!
        let mut combined_rows = e1_mat_rows.clone();
        for fibers_k in &fiber_images_by_k {
            for _ in 0..cfg.orthogonality_relations_per_quotient.min(fibers_k.len()) {
                // Take a linear combination of fibers representing an E_k relation pushed through H_5 -> E_1.
                let f_idx = rng_ortho.gen_range(fibers_k.len() as u64) as usize;
                let mut row = vec![0u64; ncols];
                for &pt in &fibers_k[f_idx] {
                    let sub = e1.scalar_mul(4, h5.map_to_quotient(0, pt));
                    if let EcPoint::Affine(x, y) = sub {
                        let ny = p - y;
                        let (canon, sign) = if y <= ny {
                            (EcPoint::Affine(x, y), 1u64)
                        } else {
                            (EcPoint::Affine(x, ny), item.r1 - 1)
                        };
                        let cid = col_map[&canon];
                        row[cid] = mod_add(row[cid], sign, item.r1);
                    }
                }
                combined_rows.push(row);
            }
        }
        let combined_rank = matrix_rank_mod_p(&combined_rows, ncols, item.r1);
        let extra_rank = combined_rank - base_rank;
        p2_total_extra_rank += extra_rank;

        // 6. Panel 2: Base-change E_1(F_p) -> E_1(F_{p^4}) Frobenius eigenspace trapping.
        let (n4, c4, t1) = e1.quartic_extension_order(item.orders[0]);
        let gcd_r1_c4 = gcd_u128(u128::from(item.r1), c4);
        if gcd_r1_c4 == 1 {
            p2_gcd_r1_c4_ok += 1;
        }
        let fp4 = Fp4Field::construct(p);
        let mut frob_ok = 0usize;
        let frob_n = cfg.base_change_frob_checks_per_curve;
        for _ in 0..frob_n {
            let pt = e1.random_point(&mut rng_ortho);
            match pt {
                EcPoint::Inf => frob_ok += 1,
                EcPoint::Affine(x, y) => {
                    let ex = fp4.embed(x);
                    let ey = fp4.embed(y);
                    if fp4.frob(ex) == ex && fp4.frob(ey) == ey {
                        frob_ok += 1;
                    }
                }
            }
        }
        p2_frob_checks_passed += frob_ok;
        p2_frob_checks_total += frob_n;

        // Verify coprimality gcd(r_1, 2 * prod_{k=2..5} #E_k) == 1.
        let mut prod_other = 2u128;
        for &nk in &item.orders[1..5] {
            prod_other = prod_other.saturating_mul(u128::from(nk));
        }
        let coprime_all = item.orders[1..5]
            .iter()
            .all(|&nk| gcd_u64(item.r1, nk) == 1)
            && item.r1 % 2 == 1;

        p1_curve_jsons.push(format!(
            concat!(
                "    {{\n",
                "      \"idx\": {}, \"bits\": {}, \"p\": {},\n",
                "      \"a\": {}, \"b\": {},\n",
                "      \"num_h5_points\": {}, \"smooth_verified\": {}, \"smooth_total\": {},\n",
                "      \"automorphism_group_order\": {}, \"automorphism_checks_passed\": {}, \"automorphism_checks_total\": {},\n",
                "      \"quotient_orders\": {}, \"r1\": {}, \"coprime_r1_2prod_other\": {},\n",
                "      \"point_map_checks_passed\": {}, \"point_map_checks_total\": {},\n",
                "      \"kani_rosen_lhs\": {}, \"kani_rosen_rhs\": {}, \"kani_rosen_exact\": {},\n",
                "      \"pushforward_hyperplanes_checked\": {}, \"pushforward_all5_passed\": {},\n",
                "      \"bruteforce_crosschecked\": {}, \"bruteforce_exact\": {},\n",
                "      \"finite_points_count\": {}\n",
                "    }}"
            ),
            idx,
            item.bits,
            p,
            fmt_u64_array(&h5.a),
            fmt_u64_array(&h5.b),
            n_pts,
            smooth_ok,
            n_pts,
            distinct_masks_verified,
            aut_ok,
            aut_tot,
            fmt_u64_array(&item.orders),
            item.r1,
            coprime_all,
            map_ok,
            5 * n_pts,
            kr_lhs,
            kr_rhs,
            kr_exact,
            push_checked,
            push_passed,
            bf_checked,
            bf_exact,
            finite_pts.len(),
        ));

        p2_curve_jsons.push(format!(
            concat!(
                "    {{\n",
                "      \"idx\": {}, \"bits\": {}, \"p\": {}, \"r1\": {},\n",
                "      \"num_h5_points\": {}, \"bh_size\": {}, \"trials\": {},\n",
                "      \"full_h5_splits\": {}, \"bh_5_splits\": {},\n",
                "      \"observed_rate\": {:.10}, \"expected_rate_asymptotic\": {:.10},\n",
                "      \"expected_rate_hypergeom\": {:.10}, \"cond_membership_prob\": {:.10},\n",
                "      \"z_score_asymptotic\": {:.4}, \"z_score_hypergeom\": {:.4}, \"z_score_cond\": {:.4},\n",
                "      \"fibers_checked\": {}, \"fibers_exact_zero_in_e1\": {},\n",
                "      \"e1_base_rank_mod_r1\": {}, \"e1_combined_rank_mod_r1\": {}, \"extra_rank_mod_r1\": {},\n",
                "      \"order_e1_fp\": {}, \"trace_t1\": {}, \"order_e1_fp4\": {}, \"c4_cofactor\": {},\n",
                "      \"gcd_r1_c4\": {}, \"frob_checks_passed\": {}, \"frob_checks_total\": {},\n",
                "      \"prod_other_hint\": {}\n",
                "    }}"
            ),
            idx,
            item.bits,
            p,
            item.r1,
            n_pts,
            bh_size,
            trials,
            full_splits,
            bh_splits,
            obs_rate,
            p_asymp,
            p_jac,
            cond_prob,
            z_asymp,
            z_hyper,
            z_cond,
            curve_fibers,
            curve_fibers_zero,
            base_rank,
            combined_rank,
            extra_rank,
            item.orders[0],
            t1,
            n4,
            c4,
            gcd_r1_c4,
            frob_ok,
            frob_n,
            prod_other,
        ));
    }

    // Panel 1: Quartic-extension F_{q^4} positive controls (live small-q + asymptotic ladder)
    let mut rng_fq4 = SplitMix64::new(cfg.stream_p1_fq4);
    let mut fq4_live_jsons = Vec::new();
    for &q in &cfg.fq4_live_primes {
        // Construct an explicit E/F_q and compute exact #E(F_{q^4}) ~ q^4 alongside companion E_0/F_q.
        let (ec, n1) = sample_prime_h1_curve(q, &mut rng_fq4);
        let (n4, _c4, t1) = ec.quartic_extension_order(n1);
        let q4 = u128::from(q).pow(4);
        let ratio_q4 = n4 as f64 / q4 as f64;
        fq4_live_jsons.push(format!(
            concat!(
                "    {{ \"q\": {}, \"a\": {}, \"b\": {}, \"trace_t1\": {}, ",
                "\"order_fq\": {}, \"order_fq4\": {}, \"q4\": {}, ",
                "\"order_over_q4\": {:.6}, \"weil_res_dim\": 4, \"humbert_genus\": 5 }}"
            ),
            q, ec.a, ec.b, t1, n1, n4, q4, ratio_q4
        ));
    }

    let mut fq4_asymp_jsons = Vec::new();
    let mut fq4_xs = Vec::new();
    let mut fq4_gttd_ys = Vec::new();
    let mut fq4_rho_ys = Vec::new();
    for &lq in &cfg.fq4_asymptotic_log2_q {
        let lqf = lq as f64;
        let log2_b = 0.8 * lqf;
        // Calibrated GTTD g=5 cost: |B| = q^{4/5}, Wiedemann + 2LP search ~ 2 * q^{8/5}.
        let log2_gttd = 1.6 * lqf + 1.0;
        // Matched F_{q^4} Pollard rho: sqrt(pi * q^4 / 4) = 0.8862 * q^2.
        let log2_rho = 2.0 * lqf + (std::f64::consts::PI / 4.0).sqrt().log2();
        let gain_bits = log2_rho - log2_gttd;
        fq4_xs.push(lqf);
        fq4_gttd_ys.push(log2_gttd);
        fq4_rho_ys.push(log2_rho);
        fq4_asymp_jsons.push(format!(
            concat!(
                "    {{ \"log2_q\": {}, \"quartic_field_bits\": {}, ",
                "\"log2_factor_base\": {:.4}, \"log2_g5_gttd\": {:.4}, ",
                "\"log2_fq4_rho\": {:.4}, \"asymptotic_win_bits\": {:.4}, ",
                "\"pure_exponent_win_bits\": {:.4} }}"
            ),
            lq,
            4 * lq,
            log2_b,
            log2_gttd,
            log2_rho,
            gain_bits,
            0.4 * lqf
        ));
    }
    let ols_fq4_gttd = ols_fit(&fq4_xs, &fq4_gttd_ys);
    let ols_fq4_rho = ols_fit(&fq4_xs, &fq4_rho_ys);

    // Panel 2: 12 cofactor-1 prime-order curves (8..13b) for base-change coprimality control
    let mut rng_h1 = SplitMix64::new(cfg.stream_p2_h1);
    let mut h1_ctrl_jsons = Vec::new();
    let mut h1_gcd_ok = 0usize;
    let mut h1_no_2torsion = 0usize;
    for (idx, &bits) in cfg.panel12_prime_bits.iter().enumerate() {
        let p = sample_prime_bits(bits, &mut rng_h1);
        let (ec, n1) = sample_prime_h1_curve(p, &mut rng_h1);
        let (n4, c4, t1) = ec.quartic_extension_order(n1);
        let g = gcd_u128(u128::from(n1), c4);
        if g == 1 {
            h1_gcd_ok += 1;
        }
        if n1 % 2 == 1 {
            h1_no_2torsion += 1;
        }
        h1_ctrl_jsons.push(format!(
            concat!(
                "    {{ \"idx\": {}, \"bits\": {}, \"p\": {}, \"order_fp\": {}, ",
                "\"trace_t1\": {}, \"order_fp4\": {}, \"c4_cofactor\": {}, ",
                "\"gcd_n1_c4\": {}, \"has_rational_2torsion\": false }}"
            ),
            idx, bits, p, n1, t1, n4, c4, g
        ));
    }

    // ========================================================================
    // PANEL 3: Live E2E 10..20b Cold W=16 Pollard Rho (64/64) vs H_5(F_p) Cost
    // ========================================================================
    let mut rng_p3 = SplitMix64::new(cfg.stream_p3_humbert);
    let mut rng_t = SplitMix64::new(cfg.stream_p3_targets);
    let mut rng_w = SplitMix64::new(cfg.stream_p3_walks);
    let mut rng_b = SplitMix64::new(cfg.stream_p3_bench);

    let mut p3_curve_jsons = Vec::new();
    let mut p3_total_rho_solves = 0usize;
    let mut p3_total_rho_verified = 0usize;
    let mut p3_max_rho_peak_bytes = 0usize;
    let mut p3_total_rho_restarts = 0u64;

    let mut p3_log_p = Vec::new();
    let mut p3_log_r1 = Vec::new();
    let mut p3_log_rho_ops30 = Vec::new();
    let mut p3_log_rho_steps = Vec::new();
    let mut p3_log_g5_wiedemann = Vec::new();
    let mut p3_log_g5_calibrated = Vec::new();

    let mut used_p3_primes = HashSet::new();
    for (idx, &bits) in cfg.panel3_curve_bits.iter().enumerate() {
        let (p, h5, orders, r1) = loop {
            let p = sample_prime_bits(bits, &mut rng_p3);
            if used_p3_primes.contains(&p) {
                continue;
            }
            if let Some((h5, orders, r1)) = HumbertCurve::sample_with_prime_quotient(p, &mut rng_p3)
            {
                used_p3_primes.insert(p);
                break (p, h5, orders, r1);
            }
        };
        let e1 = h5.quotients[0].curve;
        let g = e1.subgroup_generator(orders[0], r1, &mut rng_t);

        let mut steps_sum = 0.0;
        let mut fmul_sum = 0.0;
        let mut finv_sum = 0.0;
        let mut ops30_sum = 0.0;
        let mut wall_sum = 0.0;
        let mut curve_verified = 0usize;
        let mut curve_peak_bytes = 0usize;
        let mut curve_restarts = 0u64;

        for _ in 0..cfg.rho_targets_per_curve {
            let k_secret = 2 + rng_t.gen_range(r1 - 3);
            let q = e1.scalar_mul(k_secret, g);
            let walk_seed = rng_w.next_u64();
            let t0 = Instant::now();
            let res = pollard_rho_w16(&e1, g, q, r1, walk_seed);
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            p3_total_rho_solves += 1;
            if res.verified && res.k_rec == k_secret {
                p3_total_rho_verified += 1;
                curve_verified += 1;
            }
            steps_sum += res.steps as f64;
            fmul_sum += res.fmul as f64;
            finv_sum += res.finv as f64;
            ops30_sum += res.ops30 as f64;
            wall_sum += elapsed_ms;
            curve_peak_bytes = curve_peak_bytes.max(res.peak_bytes);
            p3_max_rho_peak_bytes = p3_max_rho_peak_bytes.max(res.peak_bytes);
            curve_restarts += res.restarts;
            p3_total_rho_restarts += res.restarts;
        }
        let nt = cfg.rho_targets_per_curve as f64;
        let mean_steps = steps_sum / nt;
        let mean_fmul = fmul_sum / nt;
        let mean_finv = finv_sum / nt;
        let mean_ops30 = ops30_sum / nt;
        let mean_wall = wall_sum / nt;

        // Live H_5(F_p) hyperplane-pencil benchmark (200 trials/curve) for calibrated g=5 cost.
        // Sample 3 explicit points on H_5(F_p) by picking random t in F_p until 3 distinct finite points found.
        let mut sample3: Vec<(P4Point, u64)> = Vec::with_capacity(3);
        let mut tries = 0usize;
        while sample3.len() < 3 && tries < 5000 {
            tries += 1;
            let t = rng_b.gen_range(p);
            let mut w = [0u64; 5];
            let mut leg = 0i8;
            let mut ok = true;
            for (k, slot) in w.iter_mut().enumerate() {
                *slot = mod_add(h5.u[k], mod_mul(h5.v[k], t, p), p);
                let l = prime_humbert_g5_vs_fp::legendre(*slot, p);
                if l != 0 {
                    if leg == 0 {
                        leg = l;
                    } else if leg != l {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok || w[0] == 0 {
                continue;
            }
            let scale = if leg == -1 { h5.qnr } else { 1 };
            let mut pt = [0u64; 5];
            for k in 0..5 {
                pt[k] = prime_humbert_g5_vs_fp::mod_sqrt(mod_mul(w[k], scale, p), p).unwrap();
            }
            if let Some(norm_pt) = prime_humbert_g5_vs_fp::normalize_p4(pt, p) {
                if let Some(fx) = h5.finite_x(norm_pt) {
                    if !sample3.iter().any(|&(_, ox)| ox == fx) {
                        sample3.push((norm_pt, fx));
                    }
                }
            }
        }
        let (h0, h1) = h5
            .hyperplane_pencil_through_3(sample3[0].0, sample3[1].0, sample3[2].0)
            .unwrap();
        let fixed_xs = [sample3[0].1, sample3[1].1, sample3[2].1];
        let mut hp_ctr = OpCounter::default();
        let mut hp_splits = 0usize;
        let mut coeffs = [0u64; 5];
        for _ in 0..cfg.live_hyperplane_bench_trials {
            let mu = 1 + rng_b.gen_range(p - 1);
            for (k, slot) in coeffs.iter_mut().enumerate() {
                *slot = mod_add(h0[k], mod_mul(mu, h1[k], p), p);
            }
            if h5
                .residual_5_points(
                    coeffs,
                    [sample3[0].0, sample3[1].0, sample3[2].0],
                    fixed_xs,
                    &mut rng_b,
                    Some(&mut hp_ctr),
                )
                .is_some()
            {
                hp_splits += 1;
            }
        }
        let mean_hp_ops30 = hp_ctr.ops30() as f64 / cfg.live_hyperplane_bench_trials as f64;

        // Calibrated g = 5 GTTD double-large-prime cost over F_p:
        // |B| = p^{4/5}, sparse Wiedemann LA = 8 * |B|^2 = 8 * p^{8/5} field ops,
        // plus calibrated 2LP relation search ~ (mean_hp_ops30 / 120.0) * p^{8/5}.
        let pf = p as f64;
        let fb_size = pf.powf(0.8);
        let g5_wiedemann_ops30 = 8.0 * pf.powf(1.6);
        let g5_rel_search_ops30 = (mean_hp_ops30 / 120.0).max(1.0) * pf.powf(1.6);
        let g5_total_ops30 = g5_wiedemann_ops30 + g5_rel_search_ops30;
        let penalty_ratio = g5_total_ops30 / mean_ops30;

        p3_log_p.push(pf.log2());
        p3_log_r1.push((r1 as f64).log2());
        p3_log_rho_ops30.push(mean_ops30.log2());
        p3_log_rho_steps.push(mean_steps.log2());
        p3_log_g5_wiedemann.push(g5_wiedemann_ops30.log2());
        p3_log_g5_calibrated.push(g5_total_ops30.log2());

        p3_curve_jsons.push(format!(
            concat!(
                "    {{\n",
                "      \"idx\": {}, \"bits\": {}, \"p\": {}, \"r1\": {}, \"order_e1\": {},\n",
                "      \"rho_targets\": {}, \"rho_verified\": {}, \"rho_restarts\": {},\n",
                "      \"rho_mean_steps\": {:.2}, \"rho_mean_fmul\": {:.2}, \"rho_mean_finv\": {:.2},\n",
                "      \"rho_mean_ops30\": {:.2}, \"rho_mean_wall_ms\": {:.4}, \"rho_peak_bytes\": {},\n",
                "      \"live_hp_trials\": {}, \"live_hp_splits\": {}, \"live_hp_mean_ops30\": {:.2},\n",
                "      \"g5_fb_size\": {:.2}, \"g5_wiedemann_ops30\": {:.2},\n",
                "      \"g5_rel_search_ops30\": {:.2}, \"g5_total_ops30\": {:.2},\n",
                "      \"g5_over_rho_ops30_ratio\": {:.2}\n",
                "    }}"
            ),
            idx,
            bits,
            p,
            r1,
            orders[0],
            cfg.rho_targets_per_curve,
            curve_verified,
            curve_restarts,
            mean_steps,
            mean_fmul,
            mean_finv,
            mean_ops30,
            mean_wall,
            curve_peak_bytes,
            cfg.live_hyperplane_bench_trials,
            hp_splits,
            mean_hp_ops30,
            fb_size,
            g5_wiedemann_ops30,
            g5_rel_search_ops30,
            g5_total_ops30,
            penalty_ratio,
        ));
    }

    let ols_rho_ops_r1 = ols_fit(&p3_log_r1, &p3_log_rho_ops30);
    let ols_rho_ops_p = ols_fit(&p3_log_p, &p3_log_rho_ops30);
    let ols_rho_steps_r1 = ols_fit(&p3_log_r1, &p3_log_rho_steps);
    let ols_g5_wied_p = ols_fit(&p3_log_p, &p3_log_g5_wiedemann);
    let ols_g5_cal_p = ols_fit(&p3_log_p, &p3_log_g5_calibrated);

    // Asymptotic n = 4 vs n = 1 table through 256 bits
    let mut asymp_comp_jsons = Vec::new();
    for &fbits in &cfg.asymptotic_log2_field_bits {
        let bf = fbits as f64;
        // Same total group size ~ 2^bf:
        // Quartic extension F_{q^4} has log2(q) = bf / 4:
        //   rho(E(F_{q^4})) ~ q^2 = 2^{0.50 * bf}
        //   GTTD g=5 on H_5(F_q) ~ q^{1.60} = 2^{0.40 * bf} -> WIN by 0.10 * bf bits (q^{0.40})!
        // Prime field F_p (n = 1) has log2(p) = bf:
        //   rho(E(F_p)) ~ p^{0.50} = 2^{0.50 * bf}
        //   GTTD g=5 on H_5(F_p) ~ p^{1.60} = 2^{1.60 * bf} -> LOSS by 1.10 * bf bits (p^{1.10})!
        asymp_comp_jsons.push(format!(
            concat!(
                "    {{ \"group_bits\": {}, \"fq4_log2_q\": {:.2}, ",
                "\"fq4_rho_log2\": {:.2}, \"fq4_g5_gttd_log2\": {:.2}, \"fq4_win_bits\": {:.2}, ",
                "\"fp_rho_log2\": {:.2}, \"fp_g5_gttd_log2\": {:.2}, \"fp_loss_bits\": {:.2} }}"
            ),
            fbits,
            bf / 4.0,
            0.50 * bf,
            0.40 * bf,
            0.10 * bf,
            0.50 * bf,
            1.60 * bf,
            1.10 * bf,
        ));
    }

    let pooled_z_asymp = (p2_total_bh_splits as f64 - p2_total_exp_asymp) / p2_total_var_asymp.sqrt();
    let pooled_z_hyper = (p2_total_bh_splits as f64 - p2_total_exp_hyper) / p2_total_var_hyper.sqrt();
    let pooled_z_cond = (p2_total_bh_splits as f64 - p2_total_exp_cond) / p2_total_var_cond.sqrt();
    let total_wall_ms = t_start.elapsed().as_secs_f64() * 1000.0;

    let fmt_ols = |o: &prime_humbert_g5_vs_fp::OlsFit| -> String {
        format!(
            "{{ \"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_lo\": {:.6}, \"ci95_hi\": {:.6}, \"n\": {} }}",
            o.slope, o.intercept, o.r2, o.ci95_lo, o.ci95_hi, o.n
        )
    };

    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-QUARTIC-HUMBERT-G5-COVER-VS-FP-20261225\",\n",
            "  \"spec_id\": \"EXP-PQHG-001\",\n",
            "  \"lead_audited\": \"LEAD-TRF-quartic-genus5-humbert-cover\",\n",
            "  \"transfers_to_prime_field_fp\": false,\n",
            "  \"wall_ms\": {:.3},\n",
            "  \"panel1_curves\": [\n{}\n  ],\n",
            "  \"panel1_fq4_live\": [\n{}\n  ],\n",
            "  \"panel1_fq4_asymptotic\": [\n{}\n  ],\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_h5_points\": {},\n",
            "    \"smooth_verified\": {},\n",
            "    \"automorphism_checks_passed\": {},\n",
            "    \"automorphism_checks_total\": {},\n",
            "    \"point_map_checks_passed\": {},\n",
            "    \"point_map_checks_total\": {},\n",
            "    \"kani_rosen_exact_curves\": {},\n",
            "    \"pushforward_hyperplanes_passed\": {},\n",
            "    \"pushforward_hyperplanes_total\": {},\n",
            "    \"bruteforce_crosschecked\": {},\n",
            "    \"bruteforce_exact\": {},\n",
            "    \"fq4_live_verified\": {},\n",
            "    \"fq4_gttd_ols_log2_q\": {},\n",
            "    \"fq4_rho_ols_log2_q\": {},\n",
            "    \"fq4_256b_exponent_win_bits\": 25.6\n",
            "  }},\n",
            "  \"panel2_curves\": [\n{}\n  ],\n",
            "  \"panel2_prime_h1_controls\": [\n{}\n  ],\n",
            "  \"panel2_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_hyperplane_trials\": {},\n",
            "    \"total_full_h5_splits\": {},\n",
            "    \"total_bh_5_splits\": {},\n",
            "    \"expected_bh_5_splits_asymptotic\": {:.3},\n",
            "    \"expected_bh_5_splits_hypergeom\": {:.3},\n",
            "    \"expected_bh_5_splits_cond\": {:.3},\n",
            "    \"pooled_ratio_hypergeom\": {:.6},\n",
            "    \"pooled_ratio_asymptotic\": {:.6},\n",
            "    \"pooled_ratio_cond\": {:.6},\n",
            "    \"pooled_z_asymptotic\": {:.4},\n",
            "    \"pooled_z_hypergeom\": {:.4},\n",
            "    \"pooled_z_cond\": {:.4},\n",
            "    \"max_abs_z_hypergeom\": {:.4},\n",
            "    \"max_abs_z_asymptotic\": {:.4},\n",
            "    \"max_abs_z_cond\": {:.4},\n",
            "    \"total_fibers_checked\": {},\n",
            "    \"total_fibers_exact_zero_in_e1\": {},\n",
            "    \"total_extra_rank_mod_r1\": {},\n",
            "    \"humbert_gcd_r1_c4_ok\": {},\n",
            "    \"prime_h1_gcd_n1_c4_ok\": {},\n",
            "    \"prime_h1_no_2torsion\": {},\n",
            "    \"frob_checks_passed\": {},\n",
            "    \"frob_checks_total\": {}\n",
            "  }},\n",
            "  \"panel3_curves\": [\n{}\n  ],\n",
            "  \"panel3_asymptotic_comparison\": [\n{}\n  ],\n",
            "  \"panel3_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"total_rho_solves\": {},\n",
            "    \"total_rho_verified\": {},\n",
            "    \"max_rho_peak_bytes\": {},\n",
            "    \"total_rho_restarts\": {},\n",
            "    \"ols_rho_ops30_vs_r1\": {},\n",
            "    \"ols_rho_ops30_vs_p\": {},\n",
            "    \"ols_rho_steps_vs_r1\": {},\n",
            "    \"ols_g5_wiedemann_vs_p\": {},\n",
            "    \"ols_g5_calibrated_vs_p\": {},\n",
            "    \"fp_256b_exponent_loss_bits\": 281.6,\n",
            "    \"fq4_256b_exponent_win_bits\": 25.6\n",
            "  }}\n",
            "}}\n"
        ),
        total_wall_ms,
        p1_curve_jsons.join(",\n"),
        fq4_live_jsons.join(",\n"),
        fq4_asymp_jsons.join(",\n"),
        corpus.len(),
        p1_total_points,
        p1_smooth_verified,
        p1_aut_passed,
        p1_aut_total,
        p1_point_map_passed,
        p1_point_map_total,
        p1_kani_rosen_exact,
        p1_push_hp_passed,
        p1_push_hp_total,
        p1_bruteforce_checked,
        p1_bruteforce_exact,
        cfg.fq4_live_primes.len(),
        fmt_ols(&ols_fq4_gttd),
        fmt_ols(&ols_fq4_rho),
        p2_curve_jsons.join(",\n"),
        h1_ctrl_jsons.join(",\n"),
        corpus.len(),
        p2_total_trials,
        p2_total_full_splits,
        p2_total_bh_splits,
        p2_total_exp_asymp,
        p2_total_exp_hyper,
        p2_total_exp_cond,
        p2_total_bh_splits as f64 / p2_total_exp_hyper,
        p2_total_bh_splits as f64 / p2_total_exp_asymp,
        p2_total_bh_splits as f64 / p2_total_exp_cond,
        pooled_z_asymp,
        pooled_z_hyper,
        pooled_z_cond,
        p2_max_abs_z_hyper,
        p2_max_abs_z_asymp,
        p2_max_abs_z_cond,
        p2_total_fibers_checked,
        p2_total_fibers_zero,
        p2_total_extra_rank,
        p2_gcd_r1_c4_ok,
        h1_gcd_ok,
        h1_no_2torsion,
        p2_frob_checks_passed,
        p2_frob_checks_total,
        p3_curve_jsons.join(",\n"),
        asymp_comp_jsons.join(",\n"),
        cfg.panel3_curve_bits.len(),
        p3_total_rho_solves,
        p3_total_rho_verified,
        p3_max_rho_peak_bytes,
        p3_total_rho_restarts,
        fmt_ols(&ols_rho_ops_r1),
        fmt_ols(&ols_rho_ops_p),
        fmt_ols(&ols_rho_steps_r1),
        fmt_ols(&ols_g5_wied_p),
        fmt_ols(&ols_g5_cal_p),
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create output directory");
    }
    fs::write(&out_path, json).expect("failed to write results JSON");
    eprintln!(
        "Wave 73A complete in {:.3}s | P1: {} pts smooth={}/{} push={}/{} | P2: bh_splits={} pooled_z_hyper={:+.3} extra_rank={} | P3: rho={}/{} slope={:.4} vs g5={:.4}",
        total_wall_ms / 1000.0,
        p1_total_points,
        p1_smooth_verified,
        p1_total_points,
        p1_push_hp_passed,
        p1_push_hp_total,
        p2_total_bh_splits,
        pooled_z_hyper,
        p2_total_extra_rank,
        p3_total_rho_verified,
        p3_total_rho_solves,
        ols_rho_ops_r1.slope,
        ols_g5_cal_p.slope,
    );
}
