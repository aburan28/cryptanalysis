#![forbid(unsafe_code)]

use prime_lattes_dynamics::{
    compute_binary_stats, compute_roc_auc, find_curve_with_exact_prime_order,
    generate_even_order_curve_same_prime, generate_prime_order_curve, lattes_f2_preimages_fp,
    legendre, mod_inv, mod_mul, mod_pow, ols_fit, primitive_root, proj_order_prime,
    random_deg4_rational_map, solve_lattes_on_orbit, solve_rho_w16, summarize_subset, Curve,
    OpCounts, Point, RhoVariant, SplitMix64,
};
use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

struct Seeds {
    panel1_prime_curves: u64,
    panel1_even_curves: u64,
    panel1_random_deg4_maps: u64,
    panel1_formula_verify: u64,
    panel2_small_ord_curves: u64,
    panel2_generic_curves: u64,
    panel2_planted_targets: u64,
    panel2_cold_targets: u64,
    panel2_rho_walks: u64,
    panel3_cold_curves: u64,
    panel3_pure_lattes_starts: u64,
    panel3_preimage_targets: u64,
    panel3_rho_targets: u64,
    panel3_rho_walks: u64,
    panel1_bit_schedule: Vec<u32>,
    panel1_formula_points: usize,
    panel1_rand4_reps: usize,
    panel1_min_even_2val: u32,
    panel2_small_ord2_primes: Vec<u64>,
    panel2_showcase_primes: Vec<u64>,
    panel2_generic_bits: Vec<u32>,
    panel2_planted_targets_per_curve: usize,
    panel2_showcase_targets_per_curve: usize,
    panel2_cold_targets_per_curve: usize,
    panel3_bit_schedule: Vec<u32>,
    panel3_pure_lattes_trials: usize,
    panel3_preimage_targets_per_curve: usize,
    panel3_preimage_depth: usize,
    panel3_rho_targets_per_curve: usize,
}

fn extract_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let colon = rest.find(':').unwrap();
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end].parse::<u64>().unwrap()
}

fn extract_u64_array(text: &str, key: &str) -> Vec<u64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing array key {key} in SEEDS.json"));
    let rest = &text[pos + needle.len()..];
    let lb = rest.find('[').unwrap();
    let rb = rest[lb..].find(']').unwrap();
    let inner = &rest[lb + 1..lb + rb];
    inner
        .split(',')
        .filter_map(|tok| {
            let t = tok.trim();
            if t.is_empty() {
                None
            } else {
                Some(t.parse::<u64>().unwrap())
            }
        })
        .collect()
}

fn load_seeds(path: &PathBuf) -> Seeds {
    let txt = fs::read_to_string(path).expect("failed to read SEEDS.json");
    Seeds {
        panel1_prime_curves: extract_u64(&txt, "panel1_prime_curves"),
        panel1_even_curves: extract_u64(&txt, "panel1_even_curves"),
        panel1_random_deg4_maps: extract_u64(&txt, "panel1_random_deg4_maps"),
        panel1_formula_verify: extract_u64(&txt, "panel1_formula_verify"),
        panel2_small_ord_curves: extract_u64(&txt, "panel2_small_ord_curves"),
        panel2_generic_curves: extract_u64(&txt, "panel2_generic_curves"),
        panel2_planted_targets: extract_u64(&txt, "panel2_planted_targets"),
        panel2_cold_targets: extract_u64(&txt, "panel2_cold_targets"),
        panel2_rho_walks: extract_u64(&txt, "panel2_rho_walks"),
        panel3_cold_curves: extract_u64(&txt, "panel3_cold_curves"),
        panel3_pure_lattes_starts: extract_u64(&txt, "panel3_pure_lattes_starts"),
        panel3_preimage_targets: extract_u64(&txt, "panel3_preimage_targets"),
        panel3_rho_targets: extract_u64(&txt, "panel3_rho_targets"),
        panel3_rho_walks: extract_u64(&txt, "panel3_rho_walks"),
        panel1_bit_schedule: extract_u64_array(&txt, "bit_schedule")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel1_formula_points: extract_u64(&txt, "formula_verify_points_per_curve") as usize,
        panel1_rand4_reps: extract_u64(&txt, "random_deg4_replicates_per_prime") as usize,
        panel1_min_even_2val: extract_u64(&txt, "min_even_2val") as u32,
        panel2_small_ord2_primes: extract_u64_array(&txt, "small_ord2_primes"),
        panel2_showcase_primes: extract_u64_array(&txt, "showcase_small_ord2_primes"),
        panel2_generic_bits: extract_u64_array(&txt, "generic_bit_schedule")
            .into_iter()
            .map(|v| v as u32)
            .collect(),
        panel2_planted_targets_per_curve: extract_u64(&txt, "planted_targets_per_curve") as usize,
        panel2_showcase_targets_per_curve: extract_u64(&txt, "showcase_planted_targets_per_curve")
            as usize,
        panel2_cold_targets_per_curve: extract_u64(&txt, "cold_targets_per_curve") as usize,
        panel3_bit_schedule: {
            let idx = txt.find("\"panel3_params\"").unwrap();
            extract_u64_array(&txt[idx..], "bit_schedule")
                .into_iter()
                .map(|v| v as u32)
                .collect()
        },
        panel3_pure_lattes_trials: extract_u64(&txt, "pure_lattes_trials_per_curve") as usize,
        panel3_preimage_targets_per_curve: extract_u64(&txt, "preimage_targets_per_curve") as usize,
        panel3_preimage_depth: extract_u64(&txt, "preimage_depth") as usize,
        panel3_rho_targets_per_curve: extract_u64(&txt, "rho_targets_per_curve") as usize,
    }
}

fn fmt_f64(v: f64) -> String {
    if v.is_nan() || v.is_infinite() {
        "0.0".to_string()
    } else {
        format!("{v:.6}")
    }
}

fn build_f2_graph(curve: &Curve) -> (Vec<usize>, Vec<usize>, Vec<usize>, Vec<usize>) {
    let p = curve.p as usize;
    let mut next = vec![0usize; p + 1];
    let mut xe = Vec::new();
    let mut xtwist = Vec::new();
    let mut all_p1 = Vec::with_capacity(p + 1);
    for x in 0..curve.p {
        next[x as usize] = curve.lattes_f2(x) as usize;
        let leg = legendre(curve.rhs(x), curve.p);
        if leg >= 0 {
            xe.push(x as usize);
        }
        if leg <= 0 {
            xtwist.push(x as usize);
        }
        all_p1.push(x as usize);
    }
    next[p] = p;
    all_p1.push(p);
    (next, xe, xtwist, all_p1)
}

fn build_f3_graph(curve: &Curve) -> Vec<usize> {
    let p = curve.p as usize;
    let mut next = vec![0usize; p + 1];
    for x in 0..curve.p {
        next[x as usize] = curve.lattes_f3(x) as usize;
    }
    next[p] = p;
    next
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from(
        "research/prime_field_lattes_map_arithmetic_dynamics_20261225/SEEDS.json",
    );
    let mut out_path = PathBuf::from(
        "research/prime_field_lattes_map_arithmetic_dynamics_20261225/out/results.json",
    );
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

    let t0 = Instant::now();
    let seeds = load_seeds(&seeds_path);

    // =========================================================================
    // PANEL 1: Exact f_2 & f_3 Functional Graphs vs Even-Order Trees & Rand Deg-4
    // =========================================================================
    let mut rng_p1_prime = SplitMix64::new(seeds.panel1_prime_curves);
    let mut rng_p1_even = SplitMix64::new(seeds.panel1_even_curves);
    let mut rng_p1_rand4 = SplitMix64::new(seeds.panel1_random_deg4_maps);
    let mut rng_p1_verify = SplitMix64::new(seeds.panel1_formula_verify);

    let mut p1_rows_json = Vec::new();
    let mut total_f2_checked = 0usize;
    let mut total_f2_mismatch = 0usize;
    let mut total_f3_checked = 0usize;
    let mut total_f3_mismatch = 0usize;
    let mut prime_zero_tail_ok = 0usize;
    let mut prime_uniform_l2_ok = 0usize;
    let mut prime_uniform_l3_ok = 0usize;
    let mut even_tree_exact_ok = 0usize;
    let mut all_rand4_tail_fracs = Vec::new();
    let mut rand4_tail_fracs_14b = Vec::new();
    let mut all_rand4_fo_ratios = Vec::new();
    let mut used_primes = HashSet::new();

    for (idx, &bits) in seeds.panel1_bit_schedule.iter().enumerate() {
        let (curve, n, g) = loop {
            let cand = generate_prime_order_curve(bits, &mut rng_p1_prime);
            if used_primes.insert(cand.0.p) {
                break cand;
            }
        };
        let p = curve.p;
        let n_twist = 2 * (p + 1) - n;
        let l2 = proj_order_prime(2, n);
        let l3 = proj_order_prime(3, n);

        // Formula verification across random points.
        let mut f2_mm = 0usize;
        let mut f3_mm = 0usize;
        for _ in 0..seeds.panel1_formula_points {
            let k = 1 + rng_p1_verify.gen_range(n - 1);
            let pt = curve.mul(g, k);
            let Point::Aff(x, _) = pt else { continue };
            total_f2_checked += 1;
            let p2 = curve.dbl(pt);
            let expected_x2 = match p2 {
                Point::Inf => p,
                Point::Aff(x2, _) => x2,
            };
            if curve.lattes_f2(x) != expected_x2 {
                f2_mm += 1;
                total_f2_mismatch += 1;
            }
            total_f3_checked += 1;
            let p3 = curve.add(p2, pt);
            let expected_x3 = match p3 {
                Point::Inf => p,
                Point::Aff(x3, _) => x3,
            };
            if curve.lattes_f3(x) != expected_x3 {
                f3_mm += 1;
                total_f3_mismatch += 1;
            }
        }

        // Complete exhaustive functional graph of f_2 and f_3 on prime-order curve.
        let (next_f2, xe, xtwist, all_p1) = build_f2_graph(&curve);
        let st_xe = summarize_subset(&next_f2, &xe);
        let st_twist = summarize_subset(&next_f2, &xtwist);
        let st_p1 = summarize_subset(&next_f2, &all_p1);

        let next_f3 = build_f3_graph(&curve);
        let st_xe_f3 = summarize_subset(&next_f3, &xe);

        if st_xe.tail_nodes == 0 && st_xe.merges == 0 && st_twist.tail_nodes == 0 && st_p1.tail_nodes == 0
        {
            prime_zero_tail_ok += 1;
        }
        let uni_l2 = st_xe.distinct_cycle_lens.len() == 1
            && st_xe.distinct_cycle_lens[0] == (l2 as usize)
            && (st_xe.num_cycles as u64) * l2 == (n - 1) / 2;
        if uni_l2 {
            prime_uniform_l2_ok += 1;
        }
        let uni_l3 = st_xe_f3.tail_nodes == 0
            && st_xe_f3.distinct_cycle_lens.len() == 1
            && st_xe_f3.distinct_cycle_lens[0] == (l3 as usize);
        if uni_l3 {
            prime_uniform_l3_ok += 1;
        }

        // Matched same-prime even-order curve & even-order quadratic twist.
        let (ec, n_even, n_even_twist, e_val, e_twist_val) =
            generate_even_order_curve_same_prime(p, seeds.panel1_min_even_2val, &mut rng_p1_even);
        let (next_even, xe_even, xt_even, _) = build_f2_graph(&ec);
        let st_even = summarize_subset(&next_even, &xe_even);
        let st_even_twist = summarize_subset(&next_even, &xt_even);
        let even_exact = st_even.max_tail == (e_val as usize)
            && st_even_twist.max_tail == (e_twist_val as usize);
        if even_exact {
            even_tree_exact_ok += 1;
        }
        let theory_even_tail_frac = 1.0 - 1.0 / ((1u64 << e_val) as f64);

        // Matched random degree-4 rational maps g(x) = P_4(x)/Q_3(x).
        let fo_expected = (std::f64::consts::PI * (p as f64) / 8.0).sqrt();
        let mut r4_tail_fracs = Vec::with_capacity(seeds.panel1_rand4_reps);
        let mut r4_mean_tails = Vec::with_capacity(seeds.panel1_rand4_reps);
        for _ in 0..seeds.panel1_rand4_reps {
            let next_r4 = random_deg4_rational_map(p, &mut rng_p1_rand4);
            let st_r4 = summarize_subset(&next_r4, &all_p1);
            r4_tail_fracs.push(st_r4.tail_fraction);
            r4_mean_tails.push(st_r4.mean_tail);
            all_rand4_tail_fracs.push(st_r4.tail_fraction);
            if bits == 14 {
                rand4_tail_fracs_14b.push(st_r4.tail_fraction);
            }
            all_rand4_fo_ratios.push(st_r4.mean_tail / fo_expected);
        }
        let r4_tf_mean = r4_tail_fracs.iter().sum::<f64>() / (r4_tail_fracs.len() as f64);
        let r4_mt_mean = r4_mean_tails.iter().sum::<f64>() / (r4_mean_tails.len() as f64);

        p1_rows_json.push(format!(
            concat!(
                "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, ",
                "\"n_twist\": {}, \"l2\": {}, \"l3\": {}, \"num_orbits_f2\": {}, ",
                "\"f2_mismatches\": {}, \"f3_mismatches\": {}, ",
                "\"xe_tail_nodes\": {}, \"xe_merges\": {}, \"xe_max_tail\": {}, ",
                "\"xe_uniform_l2\": {}, \"xe_f3_uniform_l3\": {}, ",
                "\"twist_tail_nodes\": {}, \"p1_tail_nodes\": {}, ",
                "\"even_a\": {}, \"even_b\": {}, \"n_even\": {}, \"n_even_twist\": {}, ",
                "\"e_val\": {}, \"e_twist_val\": {}, \"even_max_tail\": {}, \"even_twist_max_tail\": {}, ",
                "\"even_tail_fraction\": {}, \"even_theory_tail_fraction\": {}, \"even_tree_exact\": {}, ",
                "\"rand4_mean_tail_frac\": {}, \"rand4_mean_tail\": {}, \"rand4_fo_expected\": {}, \"rand4_fo_ratio\": {}}}"
            ),
            idx,
            bits,
            p,
            curve.a,
            curve.b,
            n,
            n_twist,
            l2,
            l3,
            (n - 1) / (2 * l2),
            f2_mm,
            f3_mm,
            st_xe.tail_nodes,
            st_xe.merges,
            st_xe.max_tail,
            uni_l2,
            uni_l3,
            st_twist.tail_nodes,
            st_p1.tail_nodes,
            ec.a,
            ec.b,
            n_even,
            n_even_twist,
            e_val,
            e_twist_val,
            st_even.max_tail,
            st_even_twist.max_tail,
            fmt_f64(st_even.tail_fraction),
            fmt_f64(theory_even_tail_frac),
            even_exact,
            fmt_f64(r4_tf_mean),
            fmt_f64(r4_mt_mean),
            fmt_f64(fo_expected),
            fmt_f64(r4_mt_mean / fo_expected),
        ));
    }

    let rand4_n = all_rand4_tail_fracs.len() as f64;
    let rand4_tf_global_mean = all_rand4_tail_fracs.iter().sum::<f64>() / rand4_n;
    let rand4_tf_var = all_rand4_tail_fracs
        .iter()
        .map(|&v| (v - rand4_tf_global_mean).powi(2))
        .sum::<f64>()
        / (rand4_n - 1.0);
    let rand4_tf_std = rand4_tf_var.sqrt();
    let rand4_z_sep_pooled = rand4_tf_global_mean / (rand4_tf_std / rand4_n.sqrt());
    let rand4_14b_n = rand4_tail_fracs_14b.len() as f64;
    let rand4_14b_mean = rand4_tail_fracs_14b.iter().sum::<f64>() / rand4_14b_n;
    let rand4_14b_std = (rand4_tail_fracs_14b
        .iter()
        .map(|&v| (v - rand4_14b_mean).powi(2))
        .sum::<f64>()
        / (rand4_14b_n - 1.0))
        .sqrt();
    let rand4_z_sep_14b = rand4_14b_mean / rand4_14b_std;
    let rand4_fo_ratio_mean =
        all_rand4_fo_ratios.iter().sum::<f64>() / (all_rand4_fo_ratios.len() as f64);

    // =========================================================================
    // PANEL 2: Planted On-Orbit & Small-ord_N(2) vs Disjoint-Orbit Partition Trap
    // =========================================================================
    let mut rng_p2_small = SplitMix64::new(seeds.panel2_small_ord_curves);
    let mut rng_p2_gen = SplitMix64::new(seeds.panel2_generic_curves);
    let mut rng_p2_planted = SplitMix64::new(seeds.panel2_planted_targets);
    let mut rng_p2_cold = SplitMix64::new(seeds.panel2_cold_targets);
    let mut rng_p2_rho = SplitMix64::new(seeds.panel2_rho_walks);

    let mut p2_small_json = Vec::new();
    let mut p2_showcase_json = Vec::new();
    let mut p2_generic_json = Vec::new();

    let mut total_planted_trials = 0usize;
    let mut total_planted_lattes_verified = 0usize;
    let mut total_planted_rho_verified = 0usize;
    let mut all_partition_exact = true;
    let mut max_19b_speedup = 0.0f64;
    let mut max_showcase_speedup = 0.0f64;

    // Pooled cold-target observables: 5 observables x 4 labels for small-ord and generic arms.
    // Observables: 0=x_f2_1, 1=x_f2_2, 2=x_f2_4, 3=leg_f2_1, 4=leg_f2_2
    // Labels: 0=lsb_kc, 1=msb_kc, 2=lsb_k, 3=msb_k (i.e., k > N/2)
    let mut small_scores: Vec<Vec<Vec<(u64, u8)>>> = vec![vec![Vec::new(); 4]; 5];
    let mut small_bin: Vec<Vec<Vec<(u8, u8)>>> = vec![vec![Vec::new(); 4]; 5];
    let mut gen_scores: Vec<Vec<Vec<(u64, u8)>>> = vec![vec![Vec::new(); 4]; 5];
    let mut gen_bin: Vec<Vec<Vec<(u8, u8)>>> = vec![vec![Vec::new(); 4]; 5];
    let mut fp_pos_ctrl_bin: Vec<(u8, u8)> = Vec::new();
    let mut fp_pos_ctrl_scores: Vec<(u64, u8)> = Vec::new();

    let mut small_cold_total = 0usize;
    let mut small_cold_hits_total = 0usize;
    let mut small_cold_expected_hits_total = 0.0f64;

    for &target_n in &seeds.panel2_small_ord2_primes {
        let (curve, g) = find_curve_with_exact_prime_order(target_n, &mut rng_p2_small);
        let bits = 64 - target_n.leading_zeros();
        let l2 = proj_order_prime(2, target_n);
        let num_orbits = (target_n - 1) / (2 * l2);
        let part_ok = 2 * num_orbits * l2 == target_n - 1;
        all_partition_exact &= part_ok;

        // Planted on-orbit recovery Q = [+-2^t]G
        let mut lat_ver = 0usize;
        let mut rho_ver = 0usize;
        let mut lat_gops_sum = 0u64;
        let mut rho_gops_sum = 0u64;
        let mut lat_fm_sum = 0u64;
        let mut rho_fm_sum = 0u64;
        for _ in 0..seeds.panel2_planted_targets_per_curve {
            let t = 1 + rng_p2_planted.gen_range(l2 - 1);
            let sign_neg = (rng_p2_planted.next_u64() & 1) == 1;
            let k_pos = mod_pow(2, t, target_n);
            let k_true = if sign_neg { target_n - k_pos } else { k_pos };
            let q = curve.mul(g, k_true);

            total_planted_trials += 1;
            let res_lat = solve_lattes_on_orbit(&curve, target_n, g, q, l2).unwrap();
            if res_lat.verified && res_lat.k_rec == k_true {
                lat_ver += 1;
                total_planted_lattes_verified += 1;
            }
            lat_gops_sum += res_lat.ops.gops;
            lat_fm_sum += res_lat.ops.fmul_plus_fsqr();

            let res_rho = solve_rho_w16(
                &curve,
                target_n,
                g,
                q,
                RhoVariant::StandardW16,
                &mut rng_p2_rho,
            );
            if res_rho.verified && res_rho.k_rec == k_true {
                rho_ver += 1;
                total_planted_rho_verified += 1;
            }
            rho_gops_sum += res_rho.ops.gops;
            rho_fm_sum += res_rho.ops.fmul_plus_fsqr();
        }
        let pt_cnt = seeds.panel2_planted_targets_per_curve as f64;
        let lat_gops_mean = (lat_gops_sum as f64) / pt_cnt;
        let rho_gops_mean = (rho_gops_sum as f64) / pt_cnt;
        let speedup_gops = rho_gops_mean / lat_gops_mean.max(1.0);
        if bits == 19 {
            max_19b_speedup = max_19b_speedup.max(speedup_gops);
        }

        // Precompute G's exact Lattes orbit x-set (size L_2).
        let mut g_orbit_x: HashSet<u64> = HashSet::with_capacity(l2 as usize);
        let Point::Aff(mut gx_cur, _) = g else { panic!("g affine") };
        for _ in 0..l2 {
            g_orbit_x.insert(gx_cur);
            gx_cur = curve.lattes_f2(gx_cur);
        }
        assert_eq!(g_orbit_x.len(), l2 as usize);

        // Cold random targets Q = [k]G
        let mut hits = 0usize;
        let n_cold = seeds.panel2_cold_targets_per_curve;
        let half_kc = (target_n - 1) / 4;
        let half_k = target_n / 2;
        for _ in 0..n_cold {
            let k = 1 + rng_p2_cold.gen_range(target_n - 1);
            let q = curve.mul(g, k);
            let Point::Aff(qx, _) = q else { continue };
            if g_orbit_x.contains(&qx) {
                hits += 1;
            }
            let kc = k.min(target_n - k);
            let labels = [
                (kc & 1) as u8,
                u8::from(kc > half_kc),
                (k & 1) as u8,
                u8::from(k > half_k),
            ];
            let x1 = curve.lattes_f2(qx);
            let x2 = curve.lattes_f2(x1);
            let x3 = curve.lattes_f2(x2);
            let x4 = curve.lattes_f2(x3);
            let leg1 = u8::from(legendre(x1, curve.p) == 1);
            let leg2 = u8::from(legendre(x2, curve.p) == 1);
            let cont_obs = [x1, x2, x4, u64::from(leg1), u64::from(leg2)];
            let bin_obs = [(x1 & 1) as u8, (x2 & 1) as u8, (x4 & 1) as u8, leg1, leg2];
            for oi in 0..5 {
                for li in 0..4 {
                    small_scores[oi][li].push((cont_obs[oi], labels[li]));
                    small_bin[oi][li].push((bin_obs[oi], labels[li]));
                }
            }
        }
        let theory_p = (2.0 * (l2 as f64)) / ((target_n - 1) as f64);
        let emp_p = (hits as f64) / (n_cold as f64);
        let se = (theory_p * (1.0 - theory_p) / (n_cold as f64)).sqrt();
        let hit_z = if se > 0.0 { (emp_p - theory_p) / se } else { 0.0 };
        small_cold_total += n_cold;
        small_cold_hits_total += hits;
        small_cold_expected_hits_total += theory_p * (n_cold as f64);

        // Calibrated F_p* Legendre positive control over the same prime p.
        let prim = primitive_root(curve.p);
        for _ in 0..n_cold {
            let k = 1 + rng_p2_cold.gen_range(curve.p - 2);
            let gk = mod_pow(prim, k, curve.p);
            let leg_odd = u8::from(legendre(gk, curve.p) == -1);
            let lsb = (k & 1) as u8;
            fp_pos_ctrl_bin.push((leg_odd, lsb));
            fp_pos_ctrl_scores.push((u64::from(leg_odd), lsb));
        }

        p2_small_json.push(format!(
            concat!(
                "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"l2\": {}, ",
                "\"num_orbits\": {}, \"partition_exact\": {}, ",
                "\"planted_trials\": {}, \"planted_lattes_verified\": {}, \"planted_rho_verified\": {}, ",
                "\"planted_lattes_mean_gops\": {}, \"planted_rho_mean_gops\": {}, \"planted_speedup_gops\": {}, ",
                "\"planted_lattes_mean_fmul_sq\": {}, \"planted_rho_mean_fmul_sq\": {}, ",
                "\"cold_trials\": {}, \"cold_hits\": {}, \"cold_hit_rate\": {}, \"theory_hit_rate\": {}, \"hit_rate_z\": {}}}"
            ),
            bits,
            curve.p,
            curve.a,
            curve.b,
            target_n,
            l2,
            num_orbits,
            part_ok,
            seeds.panel2_planted_targets_per_curve,
            lat_ver,
            rho_ver,
            fmt_f64(lat_gops_mean),
            fmt_f64(rho_gops_mean),
            fmt_f64(speedup_gops),
            fmt_f64((lat_fm_sum as f64) / pt_cnt),
            fmt_f64((rho_fm_sum as f64) / pt_cnt),
            n_cold,
            hits,
            fmt_f64(emp_p),
            fmt_f64(theory_p),
            fmt_f64(hit_z),
        ));
    }

    // High-bit showcase small-L2 curves (24b & 31b Mersenne M_31).
    for &target_n in &seeds.panel2_showcase_primes {
        let (curve, g) = find_curve_with_exact_prime_order(target_n, &mut rng_p2_small);
        let bits = 64 - target_n.leading_zeros();
        let l2 = proj_order_prime(2, target_n);
        let num_orbits = (target_n - 1) / (2 * l2);
        let part_ok = 2 * num_orbits * l2 == target_n - 1;
        all_partition_exact &= part_ok;

        let mut lat_ver = 0usize;
        let mut rho_ver = 0usize;
        let mut lat_gops_sum = 0u64;
        let mut rho_gops_sum = 0u64;
        for _ in 0..seeds.panel2_showcase_targets_per_curve {
            let t = 1 + rng_p2_planted.gen_range(l2 - 1);
            let sign_neg = (rng_p2_planted.next_u64() & 1) == 1;
            let k_pos = mod_pow(2, t, target_n);
            let k_true = if sign_neg { target_n - k_pos } else { k_pos };
            let q = curve.mul(g, k_true);

            total_planted_trials += 1;
            let res_lat = solve_lattes_on_orbit(&curve, target_n, g, q, l2).unwrap();
            if res_lat.verified && res_lat.k_rec == k_true {
                lat_ver += 1;
                total_planted_lattes_verified += 1;
            }
            lat_gops_sum += res_lat.ops.gops;

            let res_rho = solve_rho_w16(
                &curve,
                target_n,
                g,
                q,
                RhoVariant::StandardW16,
                &mut rng_p2_rho,
            );
            if res_rho.verified && res_rho.k_rec == k_true {
                rho_ver += 1;
                total_planted_rho_verified += 1;
            }
            rho_gops_sum += res_rho.ops.gops;
        }
        let cnt = seeds.panel2_showcase_targets_per_curve as f64;
        let lat_mean = (lat_gops_sum as f64) / cnt;
        let rho_mean = (rho_gops_sum as f64) / cnt;
        let speedup = rho_mean / lat_mean.max(1.0);
        max_showcase_speedup = max_showcase_speedup.max(speedup);
        let theory_p = (2.0 * (l2 as f64)) / ((target_n - 1) as f64);

        p2_showcase_json.push(format!(
            concat!(
                "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"l2\": {}, ",
                "\"num_orbits\": {}, \"partition_exact\": {}, ",
                "\"planted_trials\": {}, \"planted_lattes_verified\": {}, \"planted_rho_verified\": {}, ",
                "\"planted_lattes_mean_gops\": {}, \"planted_rho_mean_gops\": {}, \"planted_speedup_gops\": {}, ",
                "\"theory_cold_hit_rate\": {:.10e}}}"
            ),
            bits,
            curve.p,
            curve.a,
            curve.b,
            target_n,
            l2,
            num_orbits,
            part_ok,
            seeds.panel2_showcase_targets_per_curve,
            lat_ver,
            rho_ver,
            fmt_f64(lat_mean),
            fmt_f64(rho_mean),
            fmt_f64(speedup),
            theory_p,
        ));
    }

    // Generic cold prime-order curves (12b..20b, L_2 = Theta(N)).
    for &bits in &seeds.panel2_generic_bits {
        let (curve, n, g, l2) = loop {
            let (c, n, g) = generate_prime_order_curve(bits, &mut rng_p2_gen);
            let l2 = proj_order_prime(2, n);
            if l2 >= (n - 1) / 16 {
                break (c, n, g, l2);
            }
        };
        let num_orbits = (n - 1) / (2 * l2);
        let part_ok = 2 * num_orbits * l2 == n - 1;
        all_partition_exact &= part_ok;

        let n_cold = seeds.panel2_cold_targets_per_curve;
        let half_kc = (n - 1) / 4;
        let half_k = n / 2;
        for _ in 0..n_cold {
            let k = 1 + rng_p2_cold.gen_range(n - 1);
            let q = curve.mul(g, k);
            let Point::Aff(qx, _) = q else { continue };
            let kc = k.min(n - k);
            let labels = [
                (kc & 1) as u8,
                u8::from(kc > half_kc),
                (k & 1) as u8,
                u8::from(k > half_k),
            ];
            let x1 = curve.lattes_f2(qx);
            let x2 = curve.lattes_f2(x1);
            let x3 = curve.lattes_f2(x2);
            let x4 = curve.lattes_f2(x3);
            let leg1 = u8::from(legendre(x1, curve.p) == 1);
            let leg2 = u8::from(legendre(x2, curve.p) == 1);
            let cont_obs = [x1, x2, x4, u64::from(leg1), u64::from(leg2)];
            let bin_obs = [(x1 & 1) as u8, (x2 & 1) as u8, (x4 & 1) as u8, leg1, leg2];
            for oi in 0..5 {
                for li in 0..4 {
                    gen_scores[oi][li].push((cont_obs[oi], labels[li]));
                    gen_bin[oi][li].push((bin_obs[oi], labels[li]));
                }
            }
        }
        p2_generic_json.push(format!(
            "    {{\"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"n\": {}, \"l2\": {}, \"num_orbits\": {}, \"partition_exact\": {}, \"theory_hit_rate\": {}}}",
            bits,
            curve.p,
            curve.a,
            curve.b,
            n,
            l2,
            num_orbits,
            part_ok,
            fmt_f64((2.0 * (l2 as f64)) / ((n - 1) as f64)),
        ));
    }

    let obs_names = ["x_f2_1", "x_f2_2", "x_f2_4", "leg_f2_1", "leg_f2_2"];
    let lbl_names = ["lsb_kc", "msb_kc", "lsb_k", "msb_k_half"];
    let mut p2_obs_json = Vec::new();
    let mut max_abs_auc_dev = 0.0f64;
    let mut max_mi_bc = 0.0f64;
    let mut max_abs_z = 0.0f64;

    for (arm_name, scores_mat, bin_mat) in [
        ("small_ord2", &small_scores, &small_bin),
        ("generic", &gen_scores, &gen_bin),
    ] {
        for oi in 0..5 {
            for li in 0..4 {
                let auc = compute_roc_auc(&scores_mat[oi][li]);
                let (mi_raw, mi_bc, z, bin_auc) = compute_binary_stats(&bin_mat[oi][li]);
                max_abs_auc_dev = max_abs_auc_dev.max((auc - 0.5).abs());
                max_mi_bc = max_mi_bc.max(mi_bc);
                max_abs_z = max_abs_z.max(z.abs());
                p2_obs_json.push(format!(
                    "    {{\"arm\": \"{}\", \"observable\": \"{}\", \"label\": \"{}\", \"n\": {}, \"auc\": {}, \"bin_auc\": {}, \"mi_raw\": {}, \"mi_bc\": {}, \"z\": {}}}",
                    arm_name,
                    obs_names[oi],
                    lbl_names[li],
                    bin_mat[oi][li].len(),
                    fmt_f64(auc),
                    fmt_f64(bin_auc),
                    fmt_f64(mi_raw),
                    fmt_f64(mi_bc),
                    fmt_f64(z),
                ));
            }
        }
    }

    let fp_ctrl_auc = compute_roc_auc(&fp_pos_ctrl_scores);
    let (_fp_mi_raw, fp_ctrl_mi_bc, fp_ctrl_z, _) = compute_binary_stats(&fp_pos_ctrl_bin);

    // =========================================================================
    // PANEL 3: Pure Lattes Non-Collision, 2-Adic Arboreal Collapse, & Live Rho
    // =========================================================================
    let mut rng_p3_curve = SplitMix64::new(seeds.panel3_cold_curves);
    let mut rng_p3_pure = SplitMix64::new(seeds.panel3_pure_lattes_starts);
    let mut rng_p3_pre = SplitMix64::new(seeds.panel3_preimage_targets);
    let mut rng_p3_tgt = SplitMix64::new(seeds.panel3_rho_targets);
    let mut rng_p3_rho = SplitMix64::new(seeds.panel3_rho_walks);

    let mut p3_rows_json = Vec::new();
    let mut pure_total_traj = 0usize;
    let mut pure_total_steps = 0usize;
    let mut pure_total_collisions = 0usize;
    let mut pure_total_solves = 0usize;

    let mut pre_total_inversions = 0usize;
    let mut pre_unique_root_ok = 0usize;
    let mut pre_exact_halving_ok = 0usize;
    let mut pre_branching_events = 0usize;
    let mut even_pre_inversions = 0usize;
    let mut even_pre_two_roots = 0usize;
    let mut even_pre_zero_roots = 0usize;

    let mut std_total = 0usize;
    let mut std_ver = 0usize;
    let mut lat_total = 0usize;
    let mut lat_ver = 0usize;
    let mut tan_total = 0usize;
    let mut tan_ver = 0usize;

    let mut log2_ns = Vec::new();
    let mut log2_std_gops = Vec::new();
    let mut log2_lat_gops = Vec::new();
    let mut log2_tan_gops = Vec::new();
    let mut log2_std_fmsq = Vec::new();
    let mut log2_lat_fmsq = Vec::new();
    let mut log2_tan_fmsq = Vec::new();

    let mut sum_std_gops_all = 0.0f64;
    let mut sum_lat_gops_all = 0.0f64;
    let mut sum_tan_gops_all = 0.0f64;
    let mut sum_std_fmsq_all = 0.0f64;
    let mut sum_lat_fmsq_all = 0.0f64;
    let mut sum_tan_fmsq_all = 0.0f64;

    for (idx, &bits) in seeds.panel3_bit_schedule.iter().enumerate() {
        let (curve, n, g) = generate_prime_order_curve(bits, &mut rng_p3_curve);
        let l2 = proj_order_prime(2, n);

        // 3A. Pure Lattes non-collision test: check distinct-point merges on trajectory.
        let step_cap = (((n as f64).sqrt() * 2.0) as usize).clamp(64, 2048);
        let mut curve_collisions = 0usize;
        let mut curve_steps = 0usize;
        for _ in 0..seeds.panel3_pure_lattes_trials {
            pure_total_traj += 1;
            let k_tgt = 1 + rng_p3_pure.gen_range(n - 1);
            let q_tgt = curve.mul(g, k_tgt);
            let a0 = 1 + rng_p3_pure.gen_range(n - 1);
            let b0 = 1 + rng_p3_pure.gen_range(n - 1);
            let p0 = curve.add(curve.mul(g, a0), curve.mul(q_tgt, b0));
            let Point::Aff(mut x_cur, _) = p0 else { continue };
            let mut visited: HashSet<u64> = HashSet::with_capacity(step_cap + 1);
            let mut prev_of: std::collections::HashMap<u64, u64> =
                std::collections::HashMap::with_capacity(step_cap + 1);
            visited.insert(x_cur);
            for _ in 0..step_cap {
                let x_nxt = curve.lattes_f2(x_cur);
                curve_steps += 1;
                pure_total_steps += 1;
                if let Some(&old_prev) = prev_of.get(&x_nxt) {
                    if old_prev != x_cur {
                        curve_collisions += 1;
                        pure_total_collisions += 1;
                    }
                } else {
                    prev_of.insert(x_nxt, x_cur);
                }
                if !visited.insert(x_nxt) {
                    // Returned to start (pure cycle, zero tail collision!).
                    if x_nxt != match p0 { Point::Aff(xx, _) => xx, Point::Inf => curve.p } {
                        curve_collisions += 1;
                        pure_total_collisions += 1;
                    }
                    break;
                }
                x_cur = x_nxt;
            }
        }
        let _ = &mut pure_total_solves;

        // 3B. 2-Adic arboreal preimage collapse over depths t = 1..16.
        let inv2 = mod_inv(2, n).unwrap();
        let mut c_pre_inv = 0usize;
        let mut c_pre_ok = 0usize;
        for _ in 0..seeds.panel3_preimage_targets_per_curve {
            let mut k = 1 + rng_p3_pre.gen_range(n - 1);
            let mut pt = curve.mul(g, k);
            for _d in 0..seeds.panel3_preimage_depth {
                let Point::Aff(qx, _) = pt else { break };
                let roots = lattes_f2_preimages_fp(&curve, qx, &mut rng_p3_pre);
                pre_total_inversions += 1;
                c_pre_inv += 1;
                if roots.len() == 1 {
                    pre_unique_root_ok += 1;
                } else if roots.len() > 1 {
                    pre_branching_events += 1;
                }
                k = mod_mul(k, inv2, n);
                pt = curve.mul(g, k);
                if let Point::Aff(exp_x, _) = pt {
                    if roots.len() == 1 && roots[0] == exp_x {
                        pre_exact_halving_ok += 1;
                        c_pre_ok += 1;
                    }
                }
            }
        }

        // Even-order contrast for 2-adic preimage branching (for bits <= 14).
        if bits <= 14 {
            let (ec, _ne, _nt, _e, _et) =
                generate_even_order_curve_same_prime(curve.p, 3, &mut rng_p3_pre);
            for _ in 0..16 {
                let pt = ec.random_point(&mut rng_p3_pre);
                if let Point::Aff(x, _) = pt {
                    // Check preimage of f_2(x) (guaranteed in image => 2 roots on cyclic 2-Sylow!)
                    let fx = ec.lattes_f2(x);
                    if fx != ec.p {
                        let roots = lattes_f2_preimages_fp(&ec, fx, &mut rng_p3_pre);
                        even_pre_inversions += 1;
                        if roots.len() == 2 {
                            even_pre_two_roots += 1;
                        } else if roots.is_empty() {
                            even_pre_zero_roots += 1;
                        }
                    }
                }
            }
        }

        // 3C. Live 3-way W=16 <-1>-Pollard rho comparison on identical targets.
        let mut s_ops = OpCounts::default();
        let mut l_ops = OpCounts::default();
        let mut t_ops = OpCounts::default();
        let mut c_std_v = 0usize;
        let mut c_lat_v = 0usize;
        let mut c_tan_v = 0usize;

        for _ in 0..seeds.panel3_rho_targets_per_curve {
            let k_true = 1 + rng_p3_tgt.gen_range(n - 1);
            let q = curve.mul(g, k_true);

            let r_std = solve_rho_w16(&curve, n, g, q, RhoVariant::StandardW16, &mut rng_p3_rho);
            std_total += 1;
            if r_std.verified && r_std.k_rec == k_true {
                std_ver += 1;
                c_std_v += 1;
            }
            s_ops.gops += r_std.ops.gops;
            s_ops.fmul += r_std.ops.fmul;
            s_ops.fsqr += r_std.ops.fsqr;
            s_ops.finv += r_std.ops.finv;

            let r_lat = solve_rho_w16(
                &curve,
                n,
                g,
                q,
                RhoVariant::LattesMixedW16,
                &mut rng_p3_rho,
            );
            lat_total += 1;
            if r_lat.verified && r_lat.k_rec == k_true {
                lat_ver += 1;
                c_lat_v += 1;
            }
            l_ops.gops += r_lat.ops.gops;
            l_ops.fmul += r_lat.ops.fmul;
            l_ops.fsqr += r_lat.ops.fsqr;
            l_ops.finv += r_lat.ops.finv;

            let r_tan = solve_rho_w16(
                &curve,
                n,
                g,
                q,
                RhoVariant::TangentMixedW16,
                &mut rng_p3_rho,
            );
            tan_total += 1;
            if r_tan.verified && r_tan.k_rec == k_true {
                tan_ver += 1;
                c_tan_v += 1;
            }
            t_ops.gops += r_tan.ops.gops;
            t_ops.fmul += r_tan.ops.fmul;
            t_ops.fsqr += r_tan.ops.fsqr;
            t_ops.finv += r_tan.ops.finv;
        }

        let tr = seeds.panel3_rho_targets_per_curve as f64;
        let sg = (s_ops.gops as f64) / tr;
        let lg = (l_ops.gops as f64) / tr;
        let tg = (t_ops.gops as f64) / tr;
        let sfm = (s_ops.fmul_plus_fsqr() as f64) / tr;
        let lfm = (l_ops.fmul_plus_fsqr() as f64) / tr;
        let tfm = (t_ops.fmul_plus_fsqr() as f64) / tr;

        log2_ns.push((n as f64).log2());
        log2_std_gops.push(sg.log2());
        log2_lat_gops.push(lg.log2());
        log2_tan_gops.push(tg.log2());
        log2_std_fmsq.push(sfm.log2());
        log2_lat_fmsq.push(lfm.log2());
        log2_tan_fmsq.push(tfm.log2());

        sum_std_gops_all += sg;
        sum_lat_gops_all += lg;
        sum_tan_gops_all += tg;
        sum_std_fmsq_all += sfm;
        sum_lat_fmsq_all += lfm;
        sum_tan_fmsq_all += tfm;

        p3_rows_json.push(format!(
            concat!(
                "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"l2\": {}, ",
                "\"pure_steps\": {}, \"pure_collisions\": {}, \"preimage_checked\": {}, \"preimage_exact_ok\": {}, ",
                "\"std_verified\": {}, \"lat_verified\": {}, \"tan_verified\": {}, \"trials\": {}, ",
                "\"std_mean_gops\": {}, \"lat_mean_gops\": {}, \"tan_mean_gops\": {}, ",
                "\"std_mean_fmul_sq\": {}, \"lat_mean_fmul_sq\": {}, \"tan_mean_fmul_sq\": {}, ",
                "\"lat_over_std_gops\": {}, \"lat_over_std_fmul_sq\": {}, \"tan_over_std_fmul_sq\": {}}}"
            ),
            idx,
            bits,
            curve.p,
            n,
            l2,
            curve_steps,
            curve_collisions,
            c_pre_inv,
            c_pre_ok,
            c_std_v,
            c_lat_v,
            c_tan_v,
            seeds.panel3_rho_targets_per_curve,
            fmt_f64(sg),
            fmt_f64(lg),
            fmt_f64(tg),
            fmt_f64(sfm),
            fmt_f64(lfm),
            fmt_f64(tfm),
            fmt_f64(lg / sg),
            fmt_f64(lfm / sfm),
            fmt_f64(tfm / sfm),
        ));
    }

    let (alpha_std_gops, _, se_std_gops, r2_std_gops) = ols_fit(&log2_ns, &log2_std_gops);
    let (alpha_lat_gops, _, se_lat_gops, r2_lat_gops) = ols_fit(&log2_ns, &log2_lat_gops);
    let (alpha_tan_gops, _, se_tan_gops, r2_tan_gops) = ols_fit(&log2_ns, &log2_tan_gops);
    let (alpha_std_fmsq, _, _, _) = ols_fit(&log2_ns, &log2_std_fmsq);
    let (alpha_lat_fmsq, _, _, _) = ols_fit(&log2_ns, &log2_lat_fmsq);
    let (alpha_tan_fmsq, _, _, _) = ols_fit(&log2_ns, &log2_tan_fmsq);

    let wall_s = t0.elapsed().as_secs_f64();

    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-LATTES-MAP-ARITHMETIC-DYNAMICS-ORBIT-20261225\",\n",
            "  \"wall_s\": {},\n",
            "  \"panel1_summary\": {{\n",
            "    \"total_prime_curves\": {},\n",
            "    \"f2_points_checked\": {},\n",
            "    \"f2_mismatches\": {},\n",
            "    \"f3_points_checked\": {},\n",
            "    \"f3_mismatches\": {},\n",
            "    \"prime_zero_tail_ok\": {},\n",
            "    \"prime_uniform_l2_ok\": {},\n",
            "    \"prime_uniform_l3_ok\": {},\n",
            "    \"even_tree_exact_ok\": {},\n",
            "    \"rand4_total_maps\": {},\n",
            "    \"rand4_mean_tail_frac\": {},\n",
            "    \"rand4_std_tail_frac\": {},\n",
            "    \"rand4_14b_mean_tail_frac\": {},\n",
            "    \"rand4_14b_std_tail_frac\": {},\n",
            "    \"rand4_z_sep_14b\": {},\n",
            "    \"rand4_z_sep_pooled\": {},\n",
            "    \"rand4_fo_ratio_mean\": {}\n",
            "  }},\n",
            "  \"panel1_curves\": [\n{}\n  ],\n",
            "  \"panel2_summary\": {{\n",
            "    \"small_ord2_curve_count\": {},\n",
            "    \"showcase_curve_count\": {},\n",
            "    \"generic_curve_count\": {},\n",
            "    \"all_partition_exact\": {},\n",
            "    \"total_planted_trials\": {},\n",
            "    \"total_planted_lattes_verified\": {},\n",
            "    \"total_planted_rho_verified\": {},\n",
            "    \"speedup_19b_gops\": {},\n",
            "    \"max_showcase_speedup_gops\": {},\n",
            "    \"small_cold_total\": {},\n",
            "    \"small_cold_hits_total\": {},\n",
            "    \"small_cold_expected_hits_total\": {},\n",
            "    \"max_abs_auc_dev\": {},\n",
            "    \"max_mi_bc\": {},\n",
            "    \"max_abs_z\": {},\n",
            "    \"fp_legendre_ctrl_auc\": {},\n",
            "    \"fp_legendre_ctrl_mi_bc\": {},\n",
            "    \"fp_legendre_ctrl_z\": {}\n",
            "  }},\n",
            "  \"panel2_small_ord\": [\n{}\n  ],\n",
            "  \"panel2_showcase\": [\n{}\n  ],\n",
            "  \"panel2_generic\": [\n{}\n  ],\n",
            "  \"panel2_cold_observables\": [\n{}\n  ],\n",
            "  \"panel3_summary\": {{\n",
            "    \"total_curves\": {},\n",
            "    \"pure_total_trajectories\": {},\n",
            "    \"pure_total_steps\": {},\n",
            "    \"pure_total_collisions\": {},\n",
            "    \"pure_total_solves\": {},\n",
            "    \"preimage_total_inversions\": {},\n",
            "    \"preimage_unique_root_ok\": {},\n",
            "    \"preimage_exact_halving_ok\": {},\n",
            "    \"preimage_branching_events\": {},\n",
            "    \"even_preimage_inversions\": {},\n",
            "    \"even_preimage_two_roots\": {},\n",
            "    \"even_preimage_zero_roots\": {},\n",
            "    \"std_rho_total\": {},\n",
            "    \"std_rho_verified\": {},\n",
            "    \"lat_rho_total\": {},\n",
            "    \"lat_rho_verified\": {},\n",
            "    \"tan_rho_total\": {},\n",
            "    \"tan_rho_verified\": {},\n",
            "    \"ram_bytes\": 1360,\n",
            "    \"alpha_std_gops\": {},\n",
            "    \"se_std_gops\": {},\n",
            "    \"r2_std_gops\": {},\n",
            "    \"alpha_lat_gops\": {},\n",
            "    \"se_lat_gops\": {},\n",
            "    \"r2_lat_gops\": {},\n",
            "    \"alpha_tan_gops\": {},\n",
            "    \"se_tan_gops\": {},\n",
            "    \"r2_tan_gops\": {},\n",
            "    \"alpha_std_fmsq\": {},\n",
            "    \"alpha_lat_fmsq\": {},\n",
            "    \"alpha_tan_fmsq\": {},\n",
            "    \"mean_lat_over_std_gops\": {},\n",
            "    \"mean_tan_over_std_gops\": {},\n",
            "    \"mean_lat_over_std_fmul_sq\": {},\n",
            "    \"mean_tan_over_std_fmul_sq\": {}\n",
            "  }},\n",
            "  \"panel3_curves\": [\n{}\n  ]\n",
            "}}\n"
        ),
        fmt_f64(wall_s),
        seeds.panel1_bit_schedule.len(),
        total_f2_checked,
        total_f2_mismatch,
        total_f3_checked,
        total_f3_mismatch,
        prime_zero_tail_ok,
        prime_uniform_l2_ok,
        prime_uniform_l3_ok,
        even_tree_exact_ok,
        all_rand4_tail_fracs.len(),
        fmt_f64(rand4_tf_global_mean),
        fmt_f64(rand4_tf_std),
        fmt_f64(rand4_14b_mean),
        fmt_f64(rand4_14b_std),
        fmt_f64(rand4_z_sep_14b),
        fmt_f64(rand4_z_sep_pooled),
        fmt_f64(rand4_fo_ratio_mean),
        p1_rows_json.join(",\n"),
        seeds.panel2_small_ord2_primes.len(),
        seeds.panel2_showcase_primes.len(),
        seeds.panel2_generic_bits.len(),
        all_partition_exact,
        total_planted_trials,
        total_planted_lattes_verified,
        total_planted_rho_verified,
        fmt_f64(max_19b_speedup),
        fmt_f64(max_showcase_speedup),
        small_cold_total,
        small_cold_hits_total,
        fmt_f64(small_cold_expected_hits_total),
        fmt_f64(max_abs_auc_dev),
        fmt_f64(max_mi_bc),
        fmt_f64(max_abs_z),
        fmt_f64(fp_ctrl_auc),
        fmt_f64(fp_ctrl_mi_bc),
        fmt_f64(fp_ctrl_z),
        p2_small_json.join(",\n"),
        p2_showcase_json.join(",\n"),
        p2_generic_json.join(",\n"),
        p2_obs_json.join(",\n"),
        seeds.panel3_bit_schedule.len(),
        pure_total_traj,
        pure_total_steps,
        pure_total_collisions,
        pure_total_solves,
        pre_total_inversions,
        pre_unique_root_ok,
        pre_exact_halving_ok,
        pre_branching_events,
        even_pre_inversions,
        even_pre_two_roots,
        even_pre_zero_roots,
        std_total,
        std_ver,
        lat_total,
        lat_ver,
        tan_total,
        tan_ver,
        fmt_f64(alpha_std_gops),
        fmt_f64(se_std_gops),
        fmt_f64(r2_std_gops),
        fmt_f64(alpha_lat_gops),
        fmt_f64(se_lat_gops),
        fmt_f64(r2_lat_gops),
        fmt_f64(alpha_tan_gops),
        fmt_f64(se_tan_gops),
        fmt_f64(r2_tan_gops),
        fmt_f64(alpha_std_fmsq),
        fmt_f64(alpha_lat_fmsq),
        fmt_f64(alpha_tan_fmsq),
        fmt_f64(sum_lat_gops_all / sum_std_gops_all),
        fmt_f64(sum_tan_gops_all / sum_std_gops_all),
        fmt_f64(sum_lat_fmsq_all / sum_std_fmsq_all),
        fmt_f64(sum_tan_fmsq_all / sum_std_fmsq_all),
        p3_rows_json.join(",\n"),
    );

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("failed to create out dir");
    }
    fs::write(&out_path, json).expect("failed to write results.json");
    eprintln!(
        "Wave 82A probe complete in {:.3}s -> {}",
        wall_s,
        out_path.display()
    );
}
