#![forbid(unsafe_code)]

use l13_powered_ml_null::{
    build_curve_dataset, evaluate_auc_with_bootstrap, extract_combined_features,
    planted_chi_x1_labels, planted_x_parity_labels, select_labels, split_indices, AucResult,
    BoostedStumps, CurveDataset, FeatureMatrix, FeatureSet, LogisticRegression, Rng,
};
use std::env;
use std::fs;
use std::time::Instant;

const PRIMES: [u64; 3] = [100_003, 131_071, 199_999];
const CURVE_A: u64 = 3;
const MIN_ORDER: u64 = 100_001;
const TRAIN_FRAC: f64 = 0.8;
const SPLIT_SEED: u64 = 2_026_122_014;
const SHUFFLE_SEED: u64 = 2_026_122_015;
const BOOTSTRAP_SEED: u64 = 2_026_122_016;
const BOOTSTRAP_DRAWS: usize = 200;
const GBDT_ROUNDS: usize = 50;
const GBDT_LR: f64 = 0.1;
const GBDT_BINS: usize = 32;
const LOGREG_EPOCHS: usize = 120;
const LOGREG_L2: f64 = 0.001;

struct CellRecord {
    regime: String,
    target: String,
    curve_tag: String,
    feature_set: String,
    model: String,
    res: AucResult,
    contains_half: bool,
    falsifier_fired: bool,
}

#[allow(clippy::too_many_arguments)]
fn run_pair_models(
    regime: &str,
    target: &str,
    curve_tag: &str,
    fset_name: &str,
    x_tr: &FeatureMatrix,
    y_tr: &[u8],
    x_te: &FeatureMatrix,
    y_te: &[u8],
    boot_seed_base: u64,
    is_real_s3: bool,
) -> (CellRecord, CellRecord) {
    let lr = LogisticRegression::fit(x_tr, y_tr, LOGREG_L2, LOGREG_EPOCHS);
    let lr_scores = lr.predict_proba(x_te);
    let lr_res = evaluate_auc_with_bootstrap(&lr_scores, y_te, BOOTSTRAP_DRAWS, boot_seed_base);
    let lr_rec = CellRecord {
        regime: regime.to_string(),
        target: target.to_string(),
        curve_tag: curve_tag.to_string(),
        feature_set: fset_name.to_string(),
        model: "logreg".to_string(),
        res: lr_res,
        contains_half: lr_res.ci_low <= 0.5 && lr_res.ci_high >= 0.5,
        falsifier_fired: is_real_s3 && lr_res.auc >= 0.60 && lr_res.ci_low > 0.55,
    };

    let gb = BoostedStumps::fit(x_tr, y_tr, GBDT_ROUNDS, GBDT_LR, GBDT_BINS);
    let gb_scores = gb.predict_proba(x_te);
    let gb_res =
        evaluate_auc_with_bootstrap(&gb_scores, y_te, BOOTSTRAP_DRAWS, boot_seed_base + 1_000_003);
    let gb_rec = CellRecord {
        regime: regime.to_string(),
        target: target.to_string(),
        curve_tag: curve_tag.to_string(),
        feature_set: fset_name.to_string(),
        model: "gbdt".to_string(),
        res: gb_res,
        contains_half: gb_res.ci_low <= 0.5 && gb_res.ci_high >= 0.5,
        falsifier_fired: is_real_s3 && gb_res.auc >= 0.60 && gb_res.ci_low > 0.55,
    };

    (lr_rec, gb_rec)
}

fn run_otto_arm(arm: &str) {
    let seed: u64 = env::var("OTTO_SEED")
        .expect("OTTO_SEED env var required")
        .parse()
        .expect("OTTO_SEED must be u64");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS env var required");

    let ds = build_curve_dataset(PRIMES[0], CURVE_A, MIN_ORDER);
    let feats = extract_combined_features(&ds.points, ds.curve.p);
    let (tr_idx, te_idx) = split_indices(ds.points.len(), TRAIN_FRAC, SPLIT_SEED ^ seed);

    let labels = match arm {
        "real_combined" => ds.s3_labels.clone(),
        "shuffled_null" | "aa_null" => {
            let mut shuf = ds.s3_labels.clone();
            let mut rng = Rng::new(SHUFFLE_SEED.wrapping_add(seed.wrapping_mul(1_000_003)));
            rng.shuffle(&mut shuf);
            shuf
        }
        "planted_positive" => planted_x_parity_labels(&ds.points),
        other => panic!("Unknown --otto-arm: {other}"),
    };

    let x_tr = feats.select_rows(&tr_idx);
    let x_te = feats.select_rows(&te_idx);
    let y_tr = select_labels(&labels, &tr_idx);
    let y_te = select_labels(&labels, &te_idx);

    let lr = LogisticRegression::fit(&x_tr, &y_tr, LOGREG_L2, LOGREG_EPOCHS);
    let lr_res = evaluate_auc_with_bootstrap(&lr.predict_proba(&x_te), &y_te, 50, seed + 17);

    let gb = BoostedStumps::fit(&x_tr, &y_tr, GBDT_ROUNDS, GBDT_LR, GBDT_BINS);
    let gb_res = evaluate_auc_with_bootstrap(&gb.predict_proba(&x_te), &y_te, 50, seed + 31);

    let best_auc = lr_res.auc.max(gb_res.auc);
    let best_auc_ppm = (best_auc * 1_000_000.0).round() as i64;
    let lr_auc_ppm = (lr_res.auc * 1_000_000.0).round() as i64;
    let gb_auc_ppm = (gb_res.auc * 1_000_000.0).round() as i64;

    let json = format!(
        "{{\"auc_ppm\":{},\"logreg_auc_ppm\":{},\"gbdt_auc_ppm\":{},\"n_test\":{}}}\n",
        best_auc_ppm, lr_auc_ppm, gb_auc_ppm, lr_res.n_test
    );
    fs::write(&metrics_path, json).expect("Failed to write OTTO_METRICS");
    println!(
        "otto_arm={} seed={} logreg_auc={:.6} gbdt_auc={:.6} max_auc_ppm={}",
        arm, seed, lr_res.auc, gb_res.auc, best_auc_ppm
    );
}

fn format_cell_json(c: &CellRecord) -> String {
    format!(
        "    {{\"regime\":\"{}\",\"target\":\"{}\",\"curve\":\"{}\",\"feature_set\":\"{}\",\"model\":\"{}\",\"auc\":{:.6},\"ci_low\":{:.6},\"ci_high\":{:.6},\"contains_half\":{},\"falsifier_fired\":{},\"n_test\":{},\"n_pos\":{},\"n_neg\":{},\"se_null\":{:.6},\"mda_95\":{:.6}}}",
        c.regime,
        c.target,
        c.curve_tag,
        c.feature_set,
        c.model,
        c.res.auc,
        c.res.ci_low,
        c.res.ci_high,
        c.contains_half,
        c.falsifier_fired,
        c.res.n_test,
        c.res.n_pos,
        c.res.n_neg,
        c.res.se_null,
        c.res.mda_95
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;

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
            other => panic!("Unknown arg: {other}"),
        }
        i += 1;
    }

    if let Some(arm) = otto_arm {
        run_otto_arm(&arm);
        return;
    }

    let t0 = Instant::now();
    eprintln!("=== L13 Powered ML Null: building 3 prime-order curves & exact MITM S_3 ===");

    let mut datasets: Vec<CurveDataset> = Vec::new();
    let mut combined_feats: Vec<FeatureMatrix> = Vec::new();
    let mut shuffled_labels: Vec<Vec<u8>> = Vec::new();
    let mut planted_par: Vec<Vec<u8>> = Vec::new();
    let mut planted_chi: Vec<Vec<u8>> = Vec::new();
    let mut splits: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();

    for (ci, &p) in PRIMES.iter().enumerate() {
        let tc = Instant::now();
        let ds = build_curve_dataset(p, CURVE_A, MIN_ORDER);
        let rate = (ds.s3_count as f64) / (ds.points.len() as f64);
        eprintln!(
            "Curve p={} b={} r={} (N_aff={}) trace={} j={} |F_B|={} X_B={} |S_3|={} ({:.4}) [{:.2}s]",
            ds.curve.p,
            ds.curve.b,
            ds.curve.order,
            ds.points.len(),
            ds.curve.trace,
            ds.curve.j_inv,
            ds.factor_base_size,
            ds.x_bound,
            ds.s3_count,
            rate,
            tc.elapsed().as_secs_f64()
        );
        let fm = extract_combined_features(&ds.points, ds.curve.p);
        let mut shuf = ds.s3_labels.clone();
        let mut rng = Rng::new(SHUFFLE_SEED + (ci as u64) * 101);
        rng.shuffle(&mut shuf);

        let par = planted_x_parity_labels(&ds.points);
        let chi = planted_chi_x1_labels(&ds.points, ds.curve.p);
        let sp = split_indices(ds.points.len(), TRAIN_FRAC, SPLIT_SEED + (ci as u64) * 101);

        datasets.push(ds);
        combined_feats.push(fm);
        shuffled_labels.push(shuf);
        planted_par.push(par);
        planted_chi.push(chi);
        splits.push(sp);
    }

    let mut cells: Vec<CellRecord> = Vec::new();
    let mut seed_ctr = BOOTSTRAP_SEED;

    // 1. Within-curve 80/20 held-out splits: all 6 feature sets on real S_3
    eprintln!("=== Running within-curve 80/20 splits (6 feature sets x 2 models x 3 curves) ===");
    for (ci, ds) in datasets.iter().enumerate() {
        let ctag = format!("p={}", ds.curve.p);
        let (tr_idx, te_idx) = &splits[ci];
        let y_tr = select_labels(&ds.s3_labels, tr_idx);
        let y_te = select_labels(&ds.s3_labels, te_idx);

        for fset in FeatureSet::ALL {
            let fm = combined_feats[ci].slice_from_combined(fset);
            let x_tr = fm.select_rows(tr_idx);
            let x_te = fm.select_rows(te_idx);
            let (r_lr, r_gb) = run_pair_models(
                "within_curve",
                "real_s3",
                &ctag,
                fset.name(),
                &x_tr,
                &y_tr,
                &x_te,
                &y_te,
                seed_ctr,
                true,
            );
            seed_ctr += 17;
            cells.push(r_lr);
            cells.push(r_gb);
        }

        // Controls (within-curve): shuffled negative, planted x parity, planted chi(x+1)
        let x_tr_comb = combined_feats[ci].select_rows(tr_idx);
        let x_te_comb = combined_feats[ci].select_rows(te_idx);

        let (r_lr, r_gb) = run_pair_models(
            "within_curve",
            "shuffled_null",
            &ctag,
            "combined",
            &x_tr_comb,
            &select_labels(&shuffled_labels[ci], tr_idx),
            &x_te_comb,
            &select_labels(&shuffled_labels[ci], te_idx),
            seed_ctr,
            false,
        );
        seed_ctr += 17;
        cells.push(r_lr);
        cells.push(r_gb);

        // Planted x parity on bits and combined
        for fset in [FeatureSet::Bits, FeatureSet::Combined] {
            let fm = combined_feats[ci].slice_from_combined(fset);
            let (r_lr, r_gb) = run_pair_models(
                "within_curve",
                "planted_x_parity",
                &ctag,
                fset.name(),
                &fm.select_rows(tr_idx),
                &select_labels(&planted_par[ci], tr_idx),
                &fm.select_rows(te_idx),
                &select_labels(&planted_par[ci], te_idx),
                seed_ctr,
                false,
            );
            seed_ctr += 17;
            cells.push(r_lr);
            cells.push(r_gb);
        }

        // Planted chi(x+1) on legendre and combined
        for fset in [FeatureSet::Legendre, FeatureSet::Combined] {
            let fm = combined_feats[ci].slice_from_combined(fset);
            let (r_lr, r_gb) = run_pair_models(
                "within_curve",
                "planted_chi_x1",
                &ctag,
                fset.name(),
                &fm.select_rows(tr_idx),
                &select_labels(&planted_chi[ci], tr_idx),
                &fm.select_rows(te_idx),
                &select_labels(&planted_chi[ci], te_idx),
                seed_ctr,
                false,
            );
            seed_ctr += 17;
            cells.push(r_lr);
            cells.push(r_gb);
        }
    }

    // 2. Cross-curve leave-one-curve-out grouped CV (3 folds)
    eprintln!("=== Running 3-fold leave-one-curve-out grouped CV ===");
    for held_out in 0..3usize {
        let train_curves: Vec<usize> = (0..3).filter(|&i| i != held_out).collect();
        let ctag = format!("holdout_p={}", datasets[held_out].curve.p);

        let mut y_tr_real = Vec::new();
        let mut y_tr_shuf = Vec::new();
        let mut y_tr_par = Vec::new();
        let mut y_tr_chi = Vec::new();
        for &tc in &train_curves {
            y_tr_real.extend_from_slice(&datasets[tc].s3_labels);
            y_tr_shuf.extend_from_slice(&shuffled_labels[tc]);
            y_tr_par.extend_from_slice(&planted_par[tc]);
            y_tr_chi.extend_from_slice(&planted_chi[tc]);
        }

        let x_tr_all = FeatureMatrix::vstack(&[
            &combined_feats[train_curves[0]],
            &combined_feats[train_curves[1]],
        ]);
        let x_te_all = &combined_feats[held_out];

        for fset in FeatureSet::ALL {
            let x_tr = x_tr_all.slice_from_combined(fset);
            let x_te = x_te_all.slice_from_combined(fset);
            let (r_lr, r_gb) = run_pair_models(
                "grouped_cv",
                "real_s3",
                &ctag,
                fset.name(),
                &x_tr,
                &y_tr_real,
                &x_te,
                &datasets[held_out].s3_labels,
                seed_ctr,
                true,
            );
            seed_ctr += 17;
            cells.push(r_lr);
            cells.push(r_gb);
        }

        // Grouped CV controls
        let (r_lr, r_gb) = run_pair_models(
            "grouped_cv",
            "shuffled_null",
            &ctag,
            "combined",
            &x_tr_all,
            &y_tr_shuf,
            x_te_all,
            &shuffled_labels[held_out],
            seed_ctr,
            false,
        );
        seed_ctr += 17;
        cells.push(r_lr);
        cells.push(r_gb);

        for fset in [FeatureSet::Bits, FeatureSet::Combined] {
            let (r_lr, r_gb) = run_pair_models(
                "grouped_cv",
                "planted_x_parity",
                &ctag,
                fset.name(),
                &x_tr_all.slice_from_combined(fset),
                &y_tr_par,
                &x_te_all.slice_from_combined(fset),
                &planted_par[held_out],
                seed_ctr,
                false,
            );
            seed_ctr += 17;
            cells.push(r_lr);
            cells.push(r_gb);
        }

        for fset in [FeatureSet::Legendre, FeatureSet::Combined] {
            let (r_lr, r_gb) = run_pair_models(
                "grouped_cv",
                "planted_chi_x1",
                &ctag,
                fset.name(),
                &x_tr_all.slice_from_combined(fset),
                &y_tr_chi,
                &x_te_all.slice_from_combined(fset),
                &planted_chi[held_out],
                seed_ctr,
                false,
            );
            seed_ctr += 17;
            cells.push(r_lr);
            cells.push(r_gb);
        }
    }

    // Aggregate headline summaries
    let real_cells: Vec<&CellRecord> = cells.iter().filter(|c| c.target == "real_s3").collect();
    let max_real_auc = real_cells.iter().map(|c| c.res.auc).fold(0.0f64, f64::max);
    let min_real_auc = real_cells.iter().map(|c| c.res.auc).fold(1.0f64, f64::min);
    let real_ci_contains_half = real_cells.iter().filter(|c| c.contains_half).count();
    let real_le_052 = real_cells.iter().filter(|c| c.res.auc <= 0.52).count();
    let any_falsifier = real_cells.iter().any(|c| c.falsifier_fired);

    let shuf_cells: Vec<&CellRecord> =
        cells.iter().filter(|c| c.target == "shuffled_null").collect();
    let max_shuf_auc = shuf_cells.iter().map(|c| c.res.auc).fold(0.0f64, f64::max);
    let shuf_ci_contains_half = shuf_cells.iter().filter(|c| c.contains_half).count();

    let planted_cells: Vec<&CellRecord> = cells
        .iter()
        .filter(|c| c.target == "planted_x_parity" || c.target == "planted_chi_x1")
        .collect();
    let min_planted_auc = planted_cells.iter().map(|c| c.res.auc).fold(1.0f64, f64::min);
    let planted_pass = planted_cells.iter().filter(|c| c.res.auc >= 0.95).count();

    let elapsed_s = t0.elapsed().as_secs_f64();

    // Build JSON output
    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"L13-ML-NULL-20261220\",\n");
    json.push_str(&format!("  \"elapsed_seconds\": {:.3},\n", elapsed_s));
    json.push_str("  \"curves\": [\n");
    for (ci, ds) in datasets.iter().enumerate() {
        let comma = if ci + 1 < datasets.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"n_affine\":{},\"trace\":{},\"j_inv\":{},\"factor_base_size\":{},\"x_bound\":{},\"s3_count\":{},\"s3_rate\":{:.6}}}{}\n",
            ds.curve.p,
            ds.curve.a,
            ds.curve.b,
            ds.curve.order,
            ds.points.len(),
            ds.curve.trace,
            ds.curve.j_inv,
            ds.factor_base_size,
            ds.x_bound,
            ds.s3_count,
            (ds.s3_count as f64) / (ds.points.len() as f64),
            comma
        ));
    }
    json.push_str("  ],\n");
    json.push_str("  \"summary\": {\n");
    json.push_str(&format!("    \"total_real_cells\": {},\n", real_cells.len()));
    json.push_str(&format!("    \"min_real_auc\": {:.6},\n", min_real_auc));
    json.push_str(&format!("    \"max_real_auc\": {:.6},\n", max_real_auc));
    json.push_str(&format!("    \"real_cells_le_052\": {},\n", real_le_052));
    json.push_str(&format!(
        "    \"real_cells_ci_contains_050\": {},\n",
        real_ci_contains_half
    ));
    json.push_str(&format!("    \"any_falsifier_fired\": {},\n", any_falsifier));
    json.push_str(&format!("    \"total_shuffled_cells\": {},\n", shuf_cells.len()));
    json.push_str(&format!("    \"max_shuffled_auc\": {:.6},\n", max_shuf_auc));
    json.push_str(&format!(
        "    \"shuffled_cells_ci_contains_050\": {},\n",
        shuf_ci_contains_half
    ));
    json.push_str(&format!("    \"total_planted_cells\": {},\n", planted_cells.len()));
    json.push_str(&format!("    \"min_planted_auc\": {:.6},\n", min_planted_auc));
    json.push_str(&format!("    \"planted_cells_ge_095\": {}\n", planted_pass));
    json.push_str("  },\n");
    json.push_str("  \"cells\": [\n");
    for (ci, c) in cells.iter().enumerate() {
        let comma = if ci + 1 < cells.len() { "," } else { "" };
        json.push_str(&format!("{}{}\n", format_cell_json(c), comma));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(path) = out_path {
        fs::write(&path, &json).expect("Failed to write output JSON");
        eprintln!("Wrote results to {}", path);
    } else {
        print!("{}", json);
    }

    eprintln!(
        "SUMMARY: real_s3={}/{} <= 0.52 (range [{:.4}, {:.4}], CI contains 0.50: {}/{}), falsifier={}, shuffled_max={:.4} ({}/{} CI contains 0.50), planted_min={:.4} ({}/{} >= 0.95), elapsed={:.2}s",
        real_le_052,
        real_cells.len(),
        min_real_auc,
        max_real_auc,
        real_ci_contains_half,
        real_cells.len(),
        any_falsifier,
        max_shuf_auc,
        shuf_ci_contains_half,
        shuf_cells.len(),
        min_planted_auc,
        planted_pass,
        planted_cells.len(),
        elapsed_s
    );
}
