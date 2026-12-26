#![forbid(unsafe_code)]

use l5_box_transport::{
    build_factor_base, evaluate_xs, icbrt_floor, sample_random_subset, select_prime_order_curve,
    summarize_arm, translated_abscissae, ArmSummary, CoverMetrics, Point, SplitMix64,
};
use std::collections::HashSet;
use std::env;
use std::fs;
use std::time::Instant;

const PRIMES: [u64; 3] = [100_003, 131_071, 199_999];
const CURVE_A: u64 = 3;
const ROOT_SEED: u64 = 2_026_122_005;
const RANDOM_N: usize = 200;
const SMALL_X_N: usize = 20;
const SMALL_X_TARGET_BOUND: u64 = 40;
const NULL_N: usize = 200;
const NULL_AA_OFFSET: u64 = 1_000_003;

fn run_otto_single(arm: &str, p: u64) {
    let seed: u64 = env::var("OTTO_SEED")
        .expect("OTTO_SEED must be set in --otto-arm mode")
        .parse()
        .expect("OTTO_SEED must be u64");
    let metrics_path =
        env::var("OTTO_METRICS").expect("OTTO_METRICS must be set in --otto-arm mode");

    let sel = select_prime_order_curve(p, CURVE_A);
    let curve = sel.curve;
    let w1 = icbrt_floor(p);
    let w2 = 2 * w1;
    let v = build_factor_base(&curve, w1);
    let b_size = v.len();

    let mut rng = SplitMix64::new(ROOT_SEED ^ (p.wrapping_mul(0x9e37_79b9)) ^ seed.wrapping_mul(0xbf58_476d));
    let xs = match arm {
        "random" => {
            let s = curve.sample_random_point(&mut rng);
            translated_abscissae(&curve, &v, s)
        }
        "small_x" => {
            let idx = (seed as usize) % SMALL_X_N;
            let mut found = Vec::with_capacity(SMALL_X_N);
            let mut x = 0u64;
            while found.len() < SMALL_X_N && x < p {
                let r = curve.rhs(x);
                if let Some(y) = l5_box_transport::sqrt_mod(r, p) {
                    let yc = y.min(p - y);
                    found.push(Point::Affine(x, yc));
                }
                x += 1;
            }
            translated_abscissae(&curve, &v, found[idx])
        }
        "null" => sample_random_subset(p, b_size, &mut rng),
        "null_aa" => {
            let mut rng_aa = SplitMix64::new(
                ROOT_SEED
                    ^ (p.wrapping_mul(0x9e37_79b9))
                    ^ seed.wrapping_add(NULL_AA_OFFSET).wrapping_mul(0xbf58_476d),
            );
            sample_random_subset(p, b_size, &mut rng_aa)
        }
        "identity" => translated_abscissae(&curve, &v, Point::Infinity),
        other => panic!("unknown otto arm: {other}"),
    };

    let m = evaluate_xs(&xs, b_size, p, w1, w2);
    let c1_ppm = (m.c1 * 1_000_000.0).round() as u64;
    let c2_ppm = (m.c2 * 1_000_000.0).round() as u64;
    let cgap_ppm = (m.c_gap * 1_000_000.0).round() as u64;
    let json = format!(
        "{{\"c1_ppm\":{c1_ppm},\"c2_ppm\":{c2_ppm},\"cgap_ppm\":{cgap_ppm},\"cov1\":{},\"b_size\":{b_size}}}\n",
        m.cov1
    );
    fs::write(&metrics_path, json).expect("failed to write OTTO_METRICS");
}

fn arm_summary_json(s: &ArmSummary) -> String {
    let min_s_json = match s.min_s {
        Some((x, y)) => format!("[{x},{y}]"),
        None => "null".to_string(),
    };
    format!(
        "{{\"count\":{},\"min_c1\":{:.6},\"median_c1\":{:.6},\"mean_c1\":{:.6},\"max_c1\":{:.6},\"min_c2\":{:.6},\"median_c2\":{:.6},\"min_c_gap\":{:.6},\"median_c_gap\":{:.6},\"min_s\":{}}}",
        s.count,
        s.min_c1,
        s.median_c1,
        s.mean_c1,
        s.max_c1,
        s.min_c2,
        s.median_c2,
        s.min_c_gap,
        s.median_c_gap,
        min_s_json
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    let mut otto_prime: u64 = PRIMES[0];

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = Some(args[i].clone());
            }
            "--otto-arm" => {
                i += 1;
                otto_arm = Some(args[i].clone());
            }
            "--prime" => {
                i += 1;
                otto_prime = args[i].parse().expect("--prime must be u64");
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    if let Some(arm) = otto_arm {
        run_otto_single(&arm, otto_prime);
        return;
    }

    let t0 = Instant::now();
    let mut prime_entries = Vec::new();
    let mut global_min_c1 = 1.0f64;
    let mut falsifier_fired = false;
    let mut all_p1_pass = true;
    let mut all_p2_pass = true;
    let mut all_p3_pass = true;
    let mut total_neg_sym_violations = 0usize;

    for &p in &PRIMES {
        let sel = select_prime_order_curve(p, CURVE_A);
        let curve = sel.curve;
        let w1 = icbrt_floor(p);
        let w2 = 2 * w1;
        let v = build_factor_base(&curve, w1);
        let b_size = v.len();

        // Positive control: S = O
        let id_xs = translated_abscissae(&curve, &v, Point::Infinity);
        let id_metrics = evaluate_xs(&id_xs, b_size, p, w1, w2);

        // Random translations arm (200 distinct up to +-S)
        let mut rng_rand = SplitMix64::new(ROOT_SEED ^ p.wrapping_mul(0x9e37_79b9));
        let mut seen_x = HashSet::with_capacity(RANDOM_N * 2);
        let mut rand_samples: Vec<(Option<Point>, CoverMetrics)> = Vec::with_capacity(RANDOM_N);
        let mut neg_sym_violations = 0usize;

        while rand_samples.len() < RANDOM_N {
            let s = curve.sample_random_point(&mut rng_rand);
            let Point::Affine(sx, _) = s else {
                continue;
            };
            if !seen_x.insert(sx) {
                continue;
            }
            let xs = translated_abscissae(&curve, &v, s);
            let xs_neg = translated_abscissae(&curve, &v, curve.neg(s));
            if xs != xs_neg {
                neg_sym_violations += 1;
            }
            let m = evaluate_xs(&xs, b_size, p, w1, w2);
            rand_samples.push((Some(s), m));
        }

        // Structured small-x translations arm (20 canonical points with smallest x, targeting x < 40)
        let mut small_x_samples: Vec<(Option<Point>, CoverMetrics)> =
            Vec::with_capacity(SMALL_X_N);
        let mut small_x_under_40 = 0usize;
        let mut x = 0u64;
        while small_x_samples.len() < SMALL_X_N && x < p {
            let r = curve.rhs(x);
            if let Some(y) = l5_box_transport::sqrt_mod(r, p) {
                let yc = y.min(p - y);
                let s = Point::Affine(x, yc);
                if x < SMALL_X_TARGET_BOUND {
                    small_x_under_40 += 1;
                }
                let xs = translated_abscissae(&curve, &v, s);
                let xs_neg = translated_abscissae(&curve, &v, curve.neg(s));
                if xs != xs_neg {
                    neg_sym_violations += 1;
                }
                let m = evaluate_xs(&xs, b_size, p, w1, w2);
                small_x_samples.push((Some(s), m));
            }
            x += 1;
        }

        // Null control (200 size-matched random subsets of size B)
        let mut rng_null = SplitMix64::new(ROOT_SEED ^ p.wrapping_mul(0xbf58_476d));
        let mut null_samples: Vec<(Option<Point>, CoverMetrics)> = Vec::with_capacity(NULL_N);
        for _ in 0..NULL_N {
            let xs = sample_random_subset(p, b_size, &mut rng_null);
            let m = evaluate_xs(&xs, b_size, p, w1, w2);
            null_samples.push((None, m));
        }

        // A/A null stability control
        let mut rng_aa =
            SplitMix64::new(ROOT_SEED ^ (p.wrapping_add(NULL_AA_OFFSET)).wrapping_mul(0xbf58_476d));
        let mut null_aa_samples: Vec<(Option<Point>, CoverMetrics)> = Vec::with_capacity(NULL_N);
        for _ in 0..NULL_N {
            let xs = sample_random_subset(p, b_size, &mut rng_aa);
            let m = evaluate_xs(&xs, b_size, p, w1, w2);
            null_aa_samples.push((None, m));
        }

        let rand_sum = summarize_arm(&rand_samples);
        let small_sum = summarize_arm(&small_x_samples);
        let null_sum = summarize_arm(&null_samples);
        let null_aa_sum = summarize_arm(&null_aa_samples);

        let min_c1_prime = rand_sum.min_c1.min(small_sum.min_c1);
        if min_c1_prime < global_min_c1 {
            global_min_c1 = min_c1_prime;
        }
        if min_c1_prime <= 0.10 {
            falsifier_fired = true;
        }
        if min_c1_prime < 0.50 {
            all_p1_pass = false;
        }

        let rand_rel_diff = (rand_sum.median_c1 - null_sum.median_c1).abs() / null_sum.median_c1;
        let small_rel_diff = (small_sum.median_c1 - null_sum.median_c1).abs() / null_sum.median_c1;
        if rand_rel_diff > 0.05 || small_rel_diff > 0.05 {
            all_p2_pass = false;
        }

        let aa_gap = (null_sum.median_c1 - null_aa_sum.median_c1).abs();
        if id_metrics.cov1 != 1 || id_metrics.c1 > 0.05 || aa_gap > 0.02 || neg_sym_violations != 0
        {
            all_p3_pass = false;
        }
        total_neg_sym_violations += neg_sym_violations;

        eprintln!(
            "p={p} b={} r={} j={} B={b_size} W1={w1} | rand min/med={:.4}/{:.4} | small_x(lt40={small_x_under_40}) min/med={:.4}/{:.4} | null med={:.4} (aa={:.4}) | id c1={:.4}",
            curve.b,
            sel.order,
            sel.j_invariant,
            rand_sum.min_c1,
            rand_sum.median_c1,
            small_sum.min_c1,
            small_sum.median_c1,
            null_sum.median_c1,
            null_aa_sum.median_c1,
            id_metrics.c1
        );

        let entry = format!(
            "    {{\n      \"p\": {p},\n      \"a\": {CURVE_A},\n      \"b\": {},\n      \"order\": {},\n      \"j_invariant\": {},\n      \"w1\": {w1},\n      \"w2\": {w2},\n      \"b_size\": {b_size},\n      \"small_x_under_40\": {small_x_under_40},\n      \"negation_symmetry_violations\": {neg_sym_violations},\n      \"identity_control\": {{\"unique_x_count\": {}, \"cov1\": {}, \"c1\": {:.6}, \"cov2\": {}, \"c2\": {:.6}}},\n      \"random\": {},\n      \"small_x\": {},\n      \"null\": {},\n      \"null_aa\": {},\n      \"rand_vs_null_rel_diff\": {:.6},\n      \"small_x_vs_null_rel_diff\": {:.6},\n      \"aa_median_gap\": {:.6}\n    }}",
            curve.b,
            sel.order,
            sel.j_invariant,
            id_metrics.unique_x_count,
            id_metrics.cov1,
            id_metrics.c1,
            id_metrics.cov2,
            id_metrics.c2,
            arm_summary_json(&rand_sum),
            arm_summary_json(&small_sum),
            arm_summary_json(&null_sum),
            arm_summary_json(&null_aa_sum),
            rand_rel_diff,
            small_rel_diff,
            aa_gap
        );
        prime_entries.push(entry);
    }

    let elapsed_s = t0.elapsed().as_secs_f64();
    let json = format!(
        "{{\n  \"study_id\": \"L5-BOX-TRANSPORT-20261220\",\n  \"elapsed_seconds\": {elapsed_s:.6},\n  \"global_min_c1\": {global_min_c1:.6},\n  \"falsifier_fired\": {falsifier_fired},\n  \"p1_pass\": {all_p1_pass},\n  \"p2_pass\": {all_p2_pass},\n  \"p3_pass\": {all_p3_pass},\n  \"total_negation_symmetry_violations\": {total_neg_sym_violations},\n  \"primes\": [\n{}\n  ]\n}}\n",
        prime_entries.join(",\n")
    );

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("failed to write output json");
    } else {
        print!("{json}");
    }
}
