#![forbid(unsafe_code)]

use prime_field_l12_level_structure::{
    build_feature_classes, chi2_with_permutation, icbrt_floor, Curve, Point, SplitMix64,
};
use std::env;
use std::fs;
use std::time::Instant;

const PRIMES: [u64; 2] = [100_003, 131_071];
const A_COEFF: u64 = 3;
const CURVES_PER_PRIME: usize = 2;
const TARGETS_PER_CURVE: usize = 4_000;
const N_DIVS: [u64; 3] = [3, 5, 7];
const PERMS_PER_TEST: usize = 1_000;
const ROOT_SEED: u64 = 2_026_122_012;
const BONF_ALPHA: f64 = 0.01;

struct TestRecord {
    curve_id: String,
    p: u64,
    b: u64,
    r: u64,
    n_div: u64,
    feature: String,
    chi2: f64,
    df: usize,
    active_classes: usize,
    p_chi2: f64,
    p_perm: f64,
    p_bonf: f64,
    p_perm_bonf: f64,
}

fn features_for_n_div(n_div: u64) -> &'static [&'static str] {
    if n_div == 3 {
        &["coord_mod_N", "blift_mod_N", "psi_fp_mod_N", "psi_legendre"]
    } else {
        &[
            "coord_mod_N",
            "blift_mod_N",
            "psi_fp_mod_N",
            "psi_legendre",
            "psi_z_mod_N",
        ]
    }
}

fn run_otto_arm(arm: &str) {
    let seed: u64 = env::var("OTTO_SEED")
        .expect("OTTO_SEED env var required")
        .parse()
        .expect("OTTO_SEED must be u64");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS env var required");

    let mut curves = Vec::new();
    for &p in &PRIMES {
        curves.extend(Curve::select_ordinary_prime_order(
            p,
            A_COEFF,
            CURVES_PER_PRIME,
        ));
    }

    let mut rng = SplitMix64::new(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ ROOT_SEED);
    let mut all_chi2 = Vec::new();
    let mut all_p = Vec::new();

    for curve in &curves {
        let num_x = icbrt_floor(curve.order);
        let fb = curve.small_x_factor_base(num_x);
        let s2 = curve.build_s2_set(&fb);
        let targets = curve.sample_distinct_affine(TARGETS_PER_CURVE, &mut rng);

        let mut labels: Vec<u8> = match arm {
            "observed" | "null_perm" => targets
                .iter()
                .map(|&(x, y)| u8::from(curve.is_in_s3(Point::Affine(x, y), &fb, &s2)))
                .collect(),
            "planted" => targets
                .iter()
                .map(|&(x, _)| u8::from(x.is_multiple_of(3)))
                .collect(),
            other => panic!("unknown otto arm: {other}"),
        };

        if arm == "null_perm" {
            for i in (1..labels.len()).rev() {
                let j = rng.gen_range(i + 1);
                labels.swap(i, j);
            }
        }

        for &n_div in &N_DIVS {
            for &feat in features_for_n_div(n_div) {
                let (classes, num_bins) = build_feature_classes(curve, &targets, n_div, feat);
                let res = chi2_with_permutation(&classes, num_bins, &labels, 0, &mut rng);
                all_chi2.push(res.chi2);
                all_p.push(res.p_chi2);
            }
        }
    }

    let m = all_p.len() as f64;
    let sum_chi2: f64 = all_chi2.iter().sum();
    let max_chi2: f64 = all_chi2.iter().copied().fold(0.0, f64::max);
    let min_p_bonf: f64 = all_p
        .iter()
        .map(|&p| (p * m).min(1.0))
        .fold(1.0, f64::min);
    let bonf_triggers = all_p.iter().filter(|&&p| p * m < BONF_ALPHA).count();

    let metrics_json = format!(
        "{{\n  \"sum_chi2_x1000\": {},\n  \"max_chi2_x1000\": {},\n  \"min_p_bonf_ppm\": {},\n  \"bonf_triggers\": {}\n}}\n",
        (sum_chi2 * 1000.0).round() as u64,
        (max_chi2 * 1000.0).round() as u64,
        (min_p_bonf * 1_000_000.0).round() as u64,
        bonf_triggers
    );
    fs::write(&metrics_path, metrics_json).expect("failed to write OTTO_METRICS");
    println!(
        "otto_arm={arm} seed={seed} sum_chi2={sum_chi2:.3} max_chi2={max_chi2:.3} min_p_bonf={min_p_bonf:.6} triggers={bonf_triggers}"
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut output_path = String::from("results-summary.json");
    let mut otto_arm: Option<String> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--output" => {
                i += 1;
                output_path = args[i].clone();
            }
            "--otto-arm" => {
                i += 1;
                otto_arm = Some(args[i].clone());
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }

    if let Some(arm) = otto_arm {
        run_otto_arm(&arm);
        return;
    }

    let t0 = Instant::now();
    let mut rng = SplitMix64::new(ROOT_SEED);

    let mut curves = Vec::new();
    for &p in &PRIMES {
        curves.extend(Curve::select_ordinary_prime_order(
            p,
            A_COEFF,
            CURVES_PER_PRIME,
        ));
    }
    assert_eq!(curves.len(), 4);

    let mut primary_records: Vec<TestRecord> = Vec::new();
    let mut curve_summaries: Vec<String> = Vec::new();
    let mut pos_ctrl_summaries: Vec<String> = Vec::new();
    let mut null_ctrl_summaries: Vec<String> = Vec::new();

    for (idx, curve) in curves.iter().enumerate() {
        let curve_id = format!("E{idx}_p{}_b{}", curve.p, curve.b);
        let num_x = icbrt_floor(curve.order);
        let fb = curve.small_x_factor_base(num_x);
        let s2 = curve.build_s2_set(&fb);
        let targets = curve.sample_distinct_affine(TARGETS_PER_CURVE, &mut rng);

        let labels_s3: Vec<u8> = targets
            .iter()
            .map(|&(x, y)| u8::from(curve.is_in_s3(Point::Affine(x, y), &fb, &s2)))
            .collect();
        let n_decomp = labels_s3.iter().filter(|&&v| v != 0).count();
        let s3_rate = n_decomp as f64 / TARGETS_PER_CURVE as f64;

        curve_summaries.push(format!(
            "    {{\"curve_id\": \"{curve_id}\", \"p\": {}, \"a\": {}, \"b\": {}, \"r\": {}, \"b_x_coords\": {}, \"fb_size\": {}, \"s2_size\": {}, \"n_targets\": {}, \"n_decomposable\": {}, \"s3_rate\": {:.6}, \"a_mod_3_5_7\": [{}, {}, {}], \"b_mod_3_5_7\": [{}, {}, {}]}}",
            curve.p,
            curve.a,
            curve.b,
            curve.order,
            num_x,
            fb.len(),
            s2.len(),
            TARGETS_PER_CURVE,
            n_decomp,
            s3_rate,
            curve.a % 3,
            curve.a % 5,
            curve.a % 7,
            curve.b % 3,
            curve.b % 5,
            curve.b % 7,
        ));

        for &n_div in &N_DIVS {
            for &feat in features_for_n_div(n_div) {
                let (classes, num_bins) = build_feature_classes(curve, &targets, n_div, feat);
                let res = chi2_with_permutation(
                    &classes,
                    num_bins,
                    &labels_s3,
                    PERMS_PER_TEST,
                    &mut rng,
                );
                primary_records.push(TestRecord {
                    curve_id: curve_id.clone(),
                    p: curve.p,
                    b: curve.b,
                    r: curve.order,
                    n_div,
                    feature: feat.to_string(),
                    chi2: res.chi2,
                    df: res.df,
                    active_classes: res.active_classes,
                    p_chi2: res.p_chi2,
                    p_perm: res.p_perm,
                    p_bonf: 0.0,
                    p_perm_bonf: 0.0,
                });
            }
        }

        // Planted positive control: 1_{x(R) mod 3 == 0} vs coord_mod_3
        let planted_labels: Vec<u8> = targets
            .iter()
            .map(|&(x, _)| u8::from(x.is_multiple_of(3)))
            .collect();
        let (classes_c3, bins_c3) = build_feature_classes(curve, &targets, 3, "coord_mod_N");
        let pos_res = chi2_with_permutation(
            &classes_c3,
            bins_c3,
            &planted_labels,
            PERMS_PER_TEST,
            &mut rng,
        );
        pos_ctrl_summaries.push(format!(
            "    {{\"curve_id\": \"{curve_id}\", \"chi2\": {:.6}, \"df\": {}, \"p_chi2\": {:.6e}, \"p_perm\": {:.6}}}",
            pos_res.chi2, pos_res.df, pos_res.p_chi2, pos_res.p_perm
        ));

        // Shuffled-label negative control across all 14 features for this curve
        let mut null_labels = labels_s3.clone();
        for k in (1..null_labels.len()).rev() {
            let j = rng.gen_range(k + 1);
            null_labels.swap(k, j);
        }
        let mut min_null_p = 1.0f64;
        let mut max_null_chi2 = 0.0f64;
        for &n_div in &N_DIVS {
            for &feat in features_for_n_div(n_div) {
                let (classes, num_bins) = build_feature_classes(curve, &targets, n_div, feat);
                let res = chi2_with_permutation(&classes, num_bins, &null_labels, 0, &mut rng);
                min_null_p = min_null_p.min(res.p_chi2);
                max_null_chi2 = max_null_chi2.max(res.chi2);
            }
        }
        null_ctrl_summaries.push(format!(
            "    {{\"curve_id\": \"{curve_id}\", \"min_p_chi2\": {:.6}, \"max_chi2\": {:.6}}}",
            min_null_p, max_null_chi2
        ));
    }

    let m = primary_records.len();
    for rec in &mut primary_records {
        rec.p_bonf = (rec.p_chi2 * m as f64).min(1.0);
        rec.p_perm_bonf = (rec.p_perm * m as f64).min(1.0);
    }

    let min_p_raw = primary_records
        .iter()
        .map(|r| r.p_chi2)
        .fold(1.0f64, f64::min);
    let min_p_bonf = primary_records
        .iter()
        .map(|r| r.p_bonf)
        .fold(1.0f64, f64::min);
    let min_p_perm = primary_records
        .iter()
        .map(|r| r.p_perm)
        .fold(1.0f64, f64::min);
    let max_chi2 = primary_records
        .iter()
        .map(|r| r.chi2)
        .fold(0.0f64, f64::max);
    let bonf_sig_count = primary_records
        .iter()
        .filter(|r| r.p_bonf < BONF_ALPHA)
        .count();

    // Check falsifier: same (n_div, feature) Bonferroni-significant on >= 2 curves
    let mut falsifier_fired = false;
    for &n_div in &N_DIVS {
        for &feat in features_for_n_div(n_div) {
            let hits = primary_records
                .iter()
                .filter(|r| r.n_div == n_div && r.feature == feat && r.p_bonf < BONF_ALPHA)
                .count();
            if hits >= 2 {
                falsifier_fired = true;
            }
        }
    }

    let elapsed_ms = t0.elapsed().as_millis();

    let test_rows: Vec<String> = primary_records
        .iter()
        .map(|r| {
            format!(
                "    {{\"curve_id\": \"{}\", \"p\": {}, \"b\": {}, \"r\": {}, \"n_div\": {}, \"feature\": \"{}\", \"chi2\": {:.6}, \"df\": {}, \"active_classes\": {}, \"p_chi2\": {:.6}, \"p_perm\": {:.6}, \"p_bonf\": {:.6}, \"p_perm_bonf\": {:.6}}}",
                r.curve_id, r.p, r.b, r.r, r.n_div, r.feature, r.chi2, r.df, r.active_classes, r.p_chi2, r.p_perm, r.p_bonf, r.p_perm_bonf
            )
        })
        .collect();

    let json = format!(
        "{{\n  \"study_id\": \"L12-LEVEL-STRUCTURE-20261220\",\n  \"root_seed\": {},\n  \"targets_per_curve\": {},\n  \"permutations_per_test\": {},\n  \"total_tests\": {},\n  \"bonferroni_alpha\": {},\n  \"bonf_sig_count\": {},\n  \"falsifier_fired\": {},\n  \"min_p_raw\": {:.6},\n  \"min_p_bonf\": {:.6},\n  \"min_p_perm\": {:.6},\n  \"max_chi2\": {:.6},\n  \"elapsed_ms\": {},\n  \"curves\": [\n{}\n  ],\n  \"positive_control\": [\n{}\n  ],\n  \"null_control\": [\n{}\n  ],\n  \"tests\": [\n{}\n  ]\n}}\n",
        ROOT_SEED,
        TARGETS_PER_CURVE,
        PERMS_PER_TEST,
        m,
        BONF_ALPHA,
        bonf_sig_count,
        falsifier_fired,
        min_p_raw,
        min_p_bonf,
        min_p_perm,
        max_chi2,
        elapsed_ms,
        curve_summaries.join(",\n"),
        pos_ctrl_summaries.join(",\n"),
        null_ctrl_summaries.join(",\n"),
        test_rows.join(",\n")
    );

    fs::write(&output_path, json).expect("failed to write output JSON");
    println!(
        "L12 done in {elapsed_ms} ms: tests={m} bonf_sig={bonf_sig_count} falsifier_fired={falsifier_fired} min_p_raw={min_p_raw:.6} min_p_bonf={min_p_bonf:.6} min_p_perm={min_p_perm:.6} max_chi2={max_chi2:.4}"
    );
}
