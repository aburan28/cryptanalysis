#![forbid(unsafe_code)]

//! Torelli Jacobian-Carrier Census for Binary Koblitz Trace-Zero Abelian Varieties
//! at Faithful Prime Rungs n = 11 (g = 10..12) and n = 13 (g = 12..14) Over F_2.
//! Resolves LEAD-ICB-ecc2k130-jacobian-carrier.

mod gf2k;
mod hyper;
mod trigonal;
mod weil;

use gf2k::{FieldTower, SplitMix64};
use hyper::{
    count_hyper_full, exhaustive_hyper_enum, match_hyper_early_exit, sample_smooth_hyper,
    ExhaustiveHyperResult,
};
use std::fs;
use std::path::PathBuf;
use std::thread;
use std::time::Instant;
use trigonal::TrigonalCurve;
use weil::{
    clopper_pearson_upper_95, counts_from_lpoly, hyperelliptic_gap, lpoly_from_counts,
    lucas_trace, poly_divides, torelli_gap, trace_zero_lpoly, weil_restriction_lpoly,
};

const NUM_WORKERS: usize = 32;

/// Derive an independent, decorrelated worker seed from (base_seed, tid).
/// Avoids offsetting SplitMix64 state by multiples of its Weyl increment.
#[inline]
fn worker_seed(base: u64, tid: usize) -> u64 {
    let mut mix = SplitMix64::new(base ^ ((tid as u64).wrapping_add(1).wrapping_mul(0xD1B5_4A32_D192_ED03)));
    mix.next_u64() ^ mix.next_u64().rotate_left(17)
}

#[derive(Clone, Debug)]
struct ExactGenusArmRow {
    n: usize,
    a: u8,
    g: usize,
    seed: u64,
    samples: u64,
    hits: u64,
    survived_by_k: Vec<u64>,
    pruned_by_k4_frac: f64,
    clopper_pearson_95_upper: f64,
    torelli_gap: usize,
    hyper_gap: usize,
    torelli_pred_density: f64,
    hyper_pred_density: f64,
    e1_place_obstructed: bool,
}

#[derive(Clone, Debug)]
struct ExcessGenusArmRow {
    n: usize,
    a: u8,
    g: usize,
    seed: u64,
    samples: u64,
    hits: u64,
    invalid_lpolys: u64,
    clopper_pearson_95_upper: f64,
    torelli_gap: usize,
    hyper_gap: usize,
}

#[derive(Clone, Debug)]
struct TrigonalArmRow {
    family: &'static str,
    g: usize,
    seed: u64,
    samples: u64,
    invalid_lpolys: u64,
    hits_a11_e0: u64,
    hits_a11_e1: u64,
    hits_a13_e0: u64,
    hits_a13_e1: u64,
    clopper_pearson_95_upper: f64,
}

fn run_random_hyp7_positive_control(
    tower: &FieldTower,
    samples: u64,
    seed: u64,
    a7_e0: &[i128],
    a7_e1: &[i128],
    w7_e0: &[i128],
    w7_e1: &[i128],
) -> (u64, u64, u64, u64, u64) {
    let w7_e0_counts = counts_from_lpoly(w7_e0, 7);
    let w7_e1_counts = counts_from_lpoly(w7_e1, 7);
    let per_worker = samples / (NUM_WORKERS as u64);
    let rem = samples % (NUM_WORKERS as u64);

    let results: Vec<(u64, u64, u64, u64, u64)> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(NUM_WORKERS);
        for tid in 0..NUM_WORKERS {
            let chunk = per_worker + if (tid as u64) < rem { 1 } else { 0 };
            let wseed = worker_seed(seed, tid);
            let w0c = &w7_e0_counts;
            let w1c = &w7_e1_counts;
            handles.push(s.spawn(move || {
                let mut rng = SplitMix64::new(wseed);
                let mut hits_e0 = 0u64;
                let mut hits_e1 = 0u64;
                let mut invalid = 0u64;
                let mut ee_fn = 0u64;
                let mut ee_hits = 0u64;
                for _ in 0..chunk {
                    let (h, f) = sample_smooth_hyper(7, &mut rng);
                    let counts = count_hyper_full(h, f, 7, tower);
                    let Some(lpoly) = lpoly_from_counts(&counts) else {
                        invalid += 1;
                        continue;
                    };
                    let hit0 = poly_divides(a7_e0, &lpoly);
                    let hit1 = poly_divides(a7_e1, &lpoly);
                    if hit0 {
                        hits_e0 += 1;
                    }
                    if hit1 {
                        hits_e1 += 1;
                    }
                    let full_w0 = lpoly == w7_e0;
                    let full_w1 = lpoly == w7_e1;
                    let ee_w0 = match_hyper_early_exit(h, f, 7, w0c, tower).is_ok();
                    let ee_w1 = match_hyper_early_exit(h, f, 7, w1c, tower).is_ok();
                    if (full_w0 && !ee_w0) || (full_w1 && !ee_w1) {
                        ee_fn += 1;
                    }
                    if ee_w0 || ee_w1 {
                        ee_hits += 1;
                    }
                }
                (hits_e0, hits_e1, invalid, ee_fn, ee_hits)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut h0 = 0;
    let mut h1 = 0;
    let mut inv = 0;
    let mut fn_cnt = 0;
    let mut eeh = 0;
    for (a, b, c, d, e) in results {
        h0 += a;
        h1 += b;
        inv += c;
        fn_cnt += d;
        eeh += e;
    }
    (h0, h1, inv, fn_cnt, eeh)
}

fn run_early_exit_audit(
    tower: &FieldTower,
    g: usize,
    samples: u64,
    seed: u64,
    target_e0: &[i128],
    target_e1: &[i128],
) -> (u64, u64, u64) {
    let counts_e0 = counts_from_lpoly(target_e0, g);
    let counts_e1 = counts_from_lpoly(target_e1, g);
    let per_worker = samples / (NUM_WORKERS as u64);
    let rem = samples % (NUM_WORKERS as u64);

    let results: Vec<(u64, u64, u64)> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(NUM_WORKERS);
        for tid in 0..NUM_WORKERS {
            let chunk = per_worker + if (tid as u64) < rem { 1 } else { 0 };
            let wseed = worker_seed(seed, tid);
            let c0 = &counts_e0;
            let c1 = &counts_e1;
            handles.push(s.spawn(move || {
                let mut rng = SplitMix64::new(wseed);
                let mut mismatches = 0u64;
                let mut invalid = 0u64;
                let mut exact_hits = 0u64;
                for _ in 0..chunk {
                    let (h, f) = sample_smooth_hyper(g, &mut rng);
                    let counts = count_hyper_full(h, f, g, tower);
                    let Some(lpoly) = lpoly_from_counts(&counts) else {
                        invalid += 1;
                        continue;
                    };
                    let full0 = lpoly == target_e0;
                    let full1 = lpoly == target_e1;
                    let ee0 = match_hyper_early_exit(h, f, g, c0, tower).is_ok();
                    let ee1 = match_hyper_early_exit(h, f, g, c1, tower).is_ok();
                    if full0 != ee0 || full1 != ee1 {
                        mismatches += 1;
                    }
                    if full0 || full1 {
                        exact_hits += 1;
                    }
                }
                (mismatches, invalid, exact_hits)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut mis = 0;
    let mut inv = 0;
    let mut hits = 0;
    for (a, b, c) in results {
        mis += a;
        inv += b;
        hits += c;
    }
    (mis, inv, hits)
}

fn run_exact_genus_hyper_arm(
    tower: &FieldTower,
    n: usize,
    a: u8,
    g: usize,
    samples: u64,
    seed: u64,
) -> ExactGenusArmRow {
    let target_lpoly = trace_zero_lpoly(a, n);
    let target_counts = counts_from_lpoly(&target_lpoly, g);
    let e1_obstructed = target_counts[1] < target_counts[0];
    let per_worker = samples / (NUM_WORKERS as u64);
    let rem = samples % (NUM_WORKERS as u64);

    let results: Vec<(u64, Vec<u64>)> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(NUM_WORKERS);
        for tid in 0..NUM_WORKERS {
            let chunk = per_worker + if (tid as u64) < rem { 1 } else { 0 };
            let wseed = worker_seed(seed, tid);
            let tc_ref = &target_counts;
            let tl_ref = &target_lpoly;
            handles.push(s.spawn(move || {
                let mut rng = SplitMix64::new(wseed);
                let mut survived = vec![0u64; g];
                let mut hits = 0u64;
                for _ in 0..chunk {
                    let (h, f) = sample_smooth_hyper(g, &mut rng);
                    match match_hyper_early_exit(h, f, g, tc_ref, tower) {
                        Err(failed_k) => {
                            for slot in survived.iter_mut().take(failed_k - 1) {
                                *slot += 1;
                            }
                        }
                        Ok(()) => {
                            for slot in &mut survived {
                                *slot += 1;
                            }
                            let full_counts = count_hyper_full(h, f, g, tower);
                            if let Some(lpoly) = lpoly_from_counts(&full_counts) {
                                if lpoly == *tl_ref {
                                    hits += 1;
                                }
                            }
                        }
                    }
                }
                (hits, survived)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut hits = 0u64;
    let mut survived = vec![0u64; g];
    for (h_part, s_part) in results {
        hits += h_part;
        for (dst, src) in survived.iter_mut().zip(s_part.iter()) {
            *dst += *src;
        }
    }
    let pruned_by_k4 = 1.0 - (survived[3] as f64) / (samples as f64);
    let tg = torelli_gap(g);
    let hg = hyperelliptic_gap(g);
    ExactGenusArmRow {
        n,
        a,
        g,
        seed,
        samples,
        hits,
        survived_by_k: survived,
        pruned_by_k4_frac: pruned_by_k4,
        clopper_pearson_95_upper: clopper_pearson_upper_95(hits, samples),
        torelli_gap: tg,
        hyper_gap: hg,
        torelli_pred_density: 2.0f64.powi(-(tg as i32)),
        hyper_pred_density: 2.0f64.powi(-(hg as i32)),
        e1_place_obstructed: e1_obstructed,
    }
}

fn run_excess_genus_hyper_arm(
    tower: &FieldTower,
    n: usize,
    a: u8,
    g: usize,
    samples: u64,
    seed: u64,
) -> ExcessGenusArmRow {
    let target_lpoly = trace_zero_lpoly(a, n);
    let per_worker = samples / (NUM_WORKERS as u64);
    let rem = samples % (NUM_WORKERS as u64);

    let results: Vec<(u64, u64)> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(NUM_WORKERS);
        for tid in 0..NUM_WORKERS {
            let chunk = per_worker + if (tid as u64) < rem { 1 } else { 0 };
            let wseed = worker_seed(seed, tid);
            let tl_ref = &target_lpoly;
            handles.push(s.spawn(move || {
                let mut rng = SplitMix64::new(wseed);
                let mut hits = 0u64;
                let mut invalid = 0u64;
                for _ in 0..chunk {
                    let (h, f) = sample_smooth_hyper(g, &mut rng);
                    let counts = count_hyper_full(h, f, g, tower);
                    let Some(lpoly) = lpoly_from_counts(&counts) else {
                        invalid += 1;
                        continue;
                    };
                    if poly_divides(tl_ref, &lpoly) {
                        hits += 1;
                    }
                }
                (hits, invalid)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut hits = 0u64;
    let mut invalid = 0u64;
    for (h_part, inv_part) in results {
        hits += h_part;
        invalid += inv_part;
    }

    ExcessGenusArmRow {
        n,
        a,
        g,
        seed,
        samples,
        hits,
        invalid_lpolys: invalid,
        clopper_pearson_95_upper: clopper_pearson_upper_95(hits, samples),
        torelli_gap: torelli_gap(g),
        hyper_gap: hyperelliptic_gap(g),
    }
}

struct FaithfulTargets<'a> {
    a11_e0: &'a [i128],
    a11_e1: &'a [i128],
    a13_e0: &'a [i128],
    a13_e1: &'a [i128],
}

fn run_trigonal_arm(
    tower: &FieldTower,
    family: &'static str,
    g: usize,
    samples: u64,
    seed: u64,
    targets: &FaithfulTargets<'_>,
) -> TrigonalArmRow {
    let a11_e0 = targets.a11_e0;
    let a11_e1 = targets.a11_e1;
    let a13_e0 = targets.a13_e0;
    let a13_e1 = targets.a13_e1;
    let per_worker = samples / (NUM_WORKERS as u64);
    let rem = samples % (NUM_WORKERS as u64);

    let results: Vec<(u64, u64, u64, u64, u64)> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(NUM_WORKERS);
        for tid in 0..NUM_WORKERS {
            let chunk = per_worker + if (tid as u64) < rem { 1 } else { 0 };
            let wseed = worker_seed(seed, tid);
            handles.push(s.spawn(move || {
                let mut rng = SplitMix64::new(wseed);
                let mut invalid = 0u64;
                let mut h11_0 = 0u64;
                let mut h11_1 = 0u64;
                let mut h13_0 = 0u64;
                let mut h13_1 = 0u64;
                for _ in 0..chunk {
                    let c = TrigonalCurve::sample_smooth(g, &mut rng);
                    let counts = c.count_full(g, tower);
                    let Some(lpoly) = lpoly_from_counts(&counts) else {
                        invalid += 1;
                        continue;
                    };
                    if poly_divides(a11_e0, &lpoly) {
                        h11_0 += 1;
                    }
                    if poly_divides(a11_e1, &lpoly) {
                        h11_1 += 1;
                    }
                    if g >= 12 {
                        if poly_divides(a13_e0, &lpoly) {
                            h13_0 += 1;
                        }
                        if poly_divides(a13_e1, &lpoly) {
                            h13_1 += 1;
                        }
                    }
                }
                (invalid, h11_0, h11_1, h13_0, h13_1)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut invalid = 0;
    let mut h11_0 = 0;
    let mut h11_1 = 0;
    let mut h13_0 = 0;
    let mut h13_1 = 0;
    for (iv, a, b, c, d) in results {
        invalid += iv;
        h11_0 += a;
        h11_1 += b;
        h13_0 += c;
        h13_1 += d;
    }

    let tot_hits = h11_0 + h11_1 + h13_0 + h13_1;
    TrigonalArmRow {
        family,
        g,
        seed,
        samples,
        invalid_lpolys: invalid,
        hits_a11_e0: h11_0,
        hits_a11_e1: h11_1,
        hits_a13_e0: h13_0,
        hits_a13_e1: h13_1,
        clopper_pearson_95_upper: clopper_pearson_upper_95(tot_hits, samples),
    }
}

fn fmt_i128_vec(v: &[i128]) -> String {
    let parts: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn fmt_u64_vec(v: &[u64]) -> String {
    let parts: Vec<String> = v.iter().map(|x| x.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn fmt_exhaustive(r: &ExhaustiveHyperResult) -> String {
    let w0 = match r.sample_witness_a7_e0 {
        Some((h, f)) => format!("{{\"h\": {h}, \"f\": {f}}}"),
        None => "null".to_string(),
    };
    let w1 = match r.sample_witness_a7_e1 {
        Some((h, f)) => format!("{{\"h\": {h}, \"f\": {f}}}"),
        None => "null".to_string(),
    };
    format!(
        "    {{\"g\": {}, \"total_models\": {}, \"smooth_models\": {}, \"invalid_lpolys\": {}, \"hits_a5_e0\": {}, \"hits_a5_e1\": {}, \"hits_a7_e0\": {}, \"hits_a7_e1\": {}, \"hits_w7_e0\": {}, \"hits_w7_e1\": {}, \"witness_a7_e0\": {}, \"witness_a7_e1\": {}}}",
        r.g, r.total_models, r.smooth_models, r.invalid_lpoly_count,
        r.hits_a5_e0, r.hits_a5_e1, r.hits_a7_e0, r.hits_a7_e1,
        r.hits_w7_e0, r.hits_w7_e1, w0, w1
    )
}

fn main() {
    let mut out_path = PathBuf::from("results/measurements.json");
    let args: Vec<String> = std::env::args().collect();
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = PathBuf::from(&args[i + 1]);
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let tower = FieldTower::new(14);

    // Precompute exact target L-polynomials
    let a5_e0 = trace_zero_lpoly(0, 5);
    let a5_e1 = trace_zero_lpoly(1, 5);
    let a7_e0 = trace_zero_lpoly(0, 7);
    let a7_e1 = trace_zero_lpoly(1, 7);
    let w7_e0 = weil_restriction_lpoly(0, 7);
    let w7_e1 = weil_restriction_lpoly(1, 7);
    let a11_e0 = trace_zero_lpoly(0, 11);
    let a11_e1 = trace_zero_lpoly(1, 11);
    let a13_e0 = trace_zero_lpoly(0, 13);
    let a13_e1 = trace_zero_lpoly(1, 13);

    // Panel 1: Calibration controls (exhaustive hyp4..hyp7 + random hyp7 + early-exit audits)
    let targets_a5 = [a5_e0.clone(), a5_e1.clone()];
    let targets_a7 = [a7_e0.clone(), a7_e1.clone()];
    let targets_w7 = [w7_e0.clone(), w7_e1.clone()];

    let ex_rows: Vec<ExhaustiveHyperResult> = [4usize, 5, 6, 7]
        .iter()
        .map(|&g| exhaustive_hyper_enum(g, &tower, &targets_a5, &targets_a7, &targets_w7))
        .collect();
    let hyp7_ex = &ex_rows[3];

    let (rand_hyp7_e0, rand_hyp7_e1, rand_hyp7_invalid, rand_hyp7_ee_fn, rand_hyp7_ee_hits) =
        run_random_hyp7_positive_control(
            &tower,
            262_144,
            2026122501,
            &a7_e0,
            &a7_e1,
            &w7_e0,
            &w7_e1,
        );

    let (ee_mis_g10, ee_inv_g10, _) =
        run_early_exit_audit(&tower, 10, 10_000, 2026122502, &a11_e0, &a11_e1);
    let (ee_mis_g12, ee_inv_g12, _) =
        run_early_exit_audit(&tower, 12, 10_000, 2026122503, &a13_e0, &a13_e1);
    let total_ee_fn = rand_hyp7_ee_fn + ee_mis_g10 + ee_mis_g12;

    // Panel 2: Faithful prime rungs n = 11 (g = 10..12) and n = 13 (g = 12..14) hyperelliptic
    let exact_specs: [(usize, u8, usize, u64); 4] = [
        (11, 0, 10, 2026122510),
        (11, 1, 10, 2026122511),
        (13, 0, 12, 2026122512),
        (13, 1, 12, 2026122513),
    ];
    let exact_rows: Vec<ExactGenusArmRow> = exact_specs
        .iter()
        .map(|&(n, a, g, seed)| run_exact_genus_hyper_arm(&tower, n, a, g, 2_000_000, seed))
        .collect();

    let excess_specs: [(usize, u8, usize, u64); 8] = [
        (11, 0, 11, 2026122520),
        (11, 1, 11, 2026122521),
        (11, 0, 12, 2026122522),
        (11, 1, 12, 2026122523),
        (13, 0, 13, 2026122524),
        (13, 1, 13, 2026122525),
        (13, 0, 14, 2026122526),
        (13, 1, 14, 2026122527),
    ];
    let excess_rows: Vec<ExcessGenusArmRow> = excess_specs
        .iter()
        .map(|&(n, a, g, seed)| run_excess_genus_hyper_arm(&tower, n, a, g, 50_000, seed))
        .collect();

    // Panel 3: Non-hyperelliptic smooth trigonal / C_{3,m} family census at g = 10..12
    let trig_specs: [(&'static str, usize, u64); 3] = [
        ("c3_11", 10, 2026122530),
        ("hirzebruch_f3_trigonal", 11, 2026122531),
        ("c3_13", 12, 2026122532),
    ];
    let faithful_targets = FaithfulTargets {
        a11_e0: &a11_e0,
        a11_e1: &a11_e1,
        a13_e0: &a13_e0,
        a13_e1: &a13_e1,
    };
    let trig_rows: Vec<TrigonalArmRow> = trig_specs
        .iter()
        .map(|&(fam, g, seed)| {
            run_trigonal_arm(&tower, fam, g, 50_000, seed, &faithful_targets)
        })
        .collect();

    let elapsed_s = t0.elapsed().as_secs_f64();

    let panel2_exact_hits: u64 = exact_rows.iter().map(|r| r.hits).sum();
    let panel2_excess_hits: u64 = excess_rows.iter().map(|r| r.hits).sum();
    let panel2_total_hits = panel2_exact_hits + panel2_excess_hits;
    let panel2_total_curves: u64 = exact_rows.iter().map(|r| r.samples).sum::<u64>()
        + excess_rows.iter().map(|r| r.samples).sum::<u64>();
    let panel2_invalid_lpolys: u64 = excess_rows.iter().map(|r| r.invalid_lpolys).sum();

    let panel3_total_hits: u64 = trig_rows
        .iter()
        .map(|r| r.hits_a11_e0 + r.hits_a11_e1 + r.hits_a13_e0 + r.hits_a13_e1)
        .sum();
    let panel3_total_curves: u64 = trig_rows.iter().map(|r| r.samples).sum();
    let panel3_invalid_lpolys: u64 = trig_rows.iter().map(|r| r.invalid_lpolys).sum();

    let calibration_ok = hyp7_ex.hits_a7_e0 == 1536
        && hyp7_ex.hits_a7_e1 == 1536
        && ex_rows[1].hits_a5_e0 == 0
        && ex_rows[1].hits_a5_e1 == 0
        && rand_hyp7_e0 >= 5
        && rand_hyp7_e1 >= 5
        && total_ee_fn == 0
        && rand_hyp7_invalid == 0
        && ee_inv_g10 == 0
        && ee_inv_g12 == 0
        && panel2_invalid_lpolys == 0
        && panel3_invalid_lpolys == 0;

    let falsifier_triggered = (panel2_total_hits + panel3_total_hits) > 0;

    // Emit clean deterministic JSON
    let mut json = String::with_capacity(16384);
    json.push_str("{\n");
    json.push_str("  \"experiment\": \"BIN-ECC2K-TORELLI-CARRIER-N11-N13-20261225\",\n");
    json.push_str("  \"atlas_lead\": \"LEAD-ICB-ecc2k130-jacobian-carrier\",\n");
    json.push_str(&format!("  \"elapsed_s\": {:.4},\n", elapsed_s));
    json.push_str(&format!("  \"calibration_passed\": {},\n", calibration_ok));
    json.push_str(&format!(
        "  \"falsifier_triggered\": {},\n",
        falsifier_triggered
    ));
    json.push_str(&format!(
        "  \"panel1_hyp7_exhaustive_e0_carriers\": {},\n",
        hyp7_ex.hits_a7_e0
    ));
    json.push_str(&format!(
        "  \"panel1_hyp7_exhaustive_e1_carriers\": {},\n",
        hyp7_ex.hits_a7_e1
    ));
    json.push_str(&format!(
        "  \"panel1_hyp7_random_samples\": {},\n",
        262_144
    ));
    json.push_str(&format!(
        "  \"panel1_hyp7_random_e0_hits\": {},\n",
        rand_hyp7_e0
    ));
    json.push_str(&format!(
        "  \"panel1_hyp7_random_e1_hits\": {},\n",
        rand_hyp7_e1
    ));
    json.push_str(&format!(
        "  \"panel1_hyp7_random_ee_hits\": {},\n",
        rand_hyp7_ee_hits
    ));
    json.push_str(&format!(
        "  \"panel1_early_exit_false_negatives\": {},\n",
        total_ee_fn
    ));
    json.push_str(&format!(
        "  \"panel1_early_exit_audit_curves\": {},\n",
        262_144 + 20_000
    ));
    json.push_str(&format!(
        "  \"panel2_faithful_total_curves\": {},\n",
        panel2_total_curves
    ));
    json.push_str(&format!(
        "  \"panel2_faithful_total_carriers\": {},\n",
        panel2_total_hits
    ));
    json.push_str(&format!(
        "  \"panel2_invalid_lpolys\": {},\n",
        panel2_invalid_lpolys
    ));
    json.push_str(&format!(
        "  \"panel2_exact_genus_pooled_cp95_upper\": {:.12e},\n",
        clopper_pearson_upper_95(panel2_exact_hits, 8_000_000)
    ));
    json.push_str(&format!(
        "  \"panel2_excess_genus_pooled_cp95_upper\": {:.12e},\n",
        clopper_pearson_upper_95(panel2_excess_hits, 400_000)
    ));
    json.push_str(&format!(
        "  \"panel3_trigonal_total_curves\": {},\n",
        panel3_total_curves
    ));
    json.push_str(&format!(
        "  \"panel3_trigonal_total_carriers\": {},\n",
        panel3_total_hits
    ));
    json.push_str(&format!(
        "  \"panel3_invalid_lpolys\": {},\n",
        panel3_invalid_lpolys
    ));
    json.push_str(&format!(
        "  \"panel3_trigonal_pooled_cp95_upper\": {:.12e},\n",
        clopper_pearson_upper_95(panel3_total_hits, panel3_total_curves)
    ));

    // Target Lucas traces and L-polynomials
    json.push_str("  \"targets\": {\n");
    json.push_str(&format!(
        "    \"L5_E0\": {}, \"L5_E1\": {}, \"L7_E0\": {}, \"L7_E1\": {}, \"L11_E0\": {}, \"L11_E1\": {}, \"L13_E0\": {}, \"L13_E1\": {},\n",
        lucas_trace(-1, 5), lucas_trace(1, 5),
        lucas_trace(-1, 7), lucas_trace(1, 7),
        lucas_trace(-1, 11), lucas_trace(1, 11),
        lucas_trace(-1, 13), lucas_trace(1, 13)
    ));
    json.push_str(&format!("    \"L_A5_E0\": {},\n", fmt_i128_vec(&a5_e0)));
    json.push_str(&format!("    \"L_A5_E1\": {},\n", fmt_i128_vec(&a5_e1)));
    json.push_str(&format!("    \"L_A7_E0\": {},\n", fmt_i128_vec(&a7_e0)));
    json.push_str(&format!("    \"L_A7_E1\": {},\n", fmt_i128_vec(&a7_e1)));
    json.push_str(&format!("    \"L_A11_E0\": {},\n", fmt_i128_vec(&a11_e0)));
    json.push_str(&format!("    \"L_A11_E1\": {},\n", fmt_i128_vec(&a11_e1)));
    json.push_str(&format!("    \"L_A13_E0\": {},\n", fmt_i128_vec(&a13_e0)));
    json.push_str(&format!("    \"L_A13_E1\": {}\n", fmt_i128_vec(&a13_e1)));
    json.push_str("  },\n");

    // Panel 1 exhaustive rows
    json.push_str("  \"panel1_exhaustive_hyper\": [\n");
    for (idx, r) in ex_rows.iter().enumerate() {
        json.push_str(&fmt_exhaustive(r));
        if idx + 1 < ex_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ],\n");

    // Panel 2 exact genus rows
    json.push_str("  \"panel2_exact_genus_rows\": [\n");
    for (idx, r) in exact_rows.iter().enumerate() {
        json.push_str(&format!(
            "    {{\"n\": {}, \"a\": {}, \"g\": {}, \"seed\": {}, \"samples\": {}, \"hits\": {}, \"pruned_by_k4_frac\": {:.8}, \"clopper_pearson_95_upper\": {:.12e}, \"torelli_gap\": {}, \"hyper_gap\": {}, \"torelli_pred_density\": {:.12e}, \"hyper_pred_density\": {:.12e}, \"e1_place_obstructed\": {}, \"survived_by_k\": {}}}",
            r.n, r.a, r.g, r.seed, r.samples, r.hits,
            r.pruned_by_k4_frac, r.clopper_pearson_95_upper,
            r.torelli_gap, r.hyper_gap,
            r.torelli_pred_density, r.hyper_pred_density,
            r.e1_place_obstructed, fmt_u64_vec(&r.survived_by_k)
        ));
        if idx + 1 < exact_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ],\n");

    // Panel 2 excess genus rows
    json.push_str("  \"panel2_excess_genus_rows\": [\n");
    for (idx, r) in excess_rows.iter().enumerate() {
        json.push_str(&format!(
            "    {{\"n\": {}, \"a\": {}, \"g\": {}, \"seed\": {}, \"samples\": {}, \"hits\": {}, \"invalid_lpolys\": {}, \"clopper_pearson_95_upper\": {:.12e}, \"torelli_gap\": {}, \"hyper_gap\": {}}}",
            r.n, r.a, r.g, r.seed, r.samples, r.hits, r.invalid_lpolys,
            r.clopper_pearson_95_upper, r.torelli_gap, r.hyper_gap
        ));
        if idx + 1 < excess_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ],\n");

    // Panel 3 trigonal rows
    json.push_str("  \"panel3_trigonal_rows\": [\n");
    for (idx, r) in trig_rows.iter().enumerate() {
        json.push_str(&format!(
            "    {{\"family\": \"{}\", \"g\": {}, \"seed\": {}, \"samples\": {}, \"invalid_lpolys\": {}, \"hits_a11_e0\": {}, \"hits_a11_e1\": {}, \"hits_a13_e0\": {}, \"hits_a13_e1\": {}, \"clopper_pearson_95_upper\": {:.12e}}}",
            r.family, r.g, r.seed, r.samples, r.invalid_lpolys,
            r.hits_a11_e0, r.hits_a11_e1, r.hits_a13_e0, r.hits_a13_e1,
            r.clopper_pearson_95_upper
        ));
        if idx + 1 < trig_rows.len() {
            json.push(',');
        }
        json.push('\n');
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, json).expect("write measurements.json");

    println!(
        "DONE in {:.3}s | cal={} | hyp7_ex={}/{} | hyp7_rand={}/{} | ee_fn={} | p2_hits={}/{} | p3_hits={}/{} | falsifier={}",
        elapsed_s,
        calibration_ok,
        hyp7_ex.hits_a7_e0,
        hyp7_ex.hits_a7_e1,
        rand_hyp7_e0,
        rand_hyp7_e1,
        total_ee_fn,
        panel2_total_hits,
        panel2_total_curves,
        panel3_total_hits,
        panel3_total_curves,
        falsifier_triggered
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hyper::{count_hyper_bruteforce, is_smooth_hyper};
    use crate::weil::{has_valid_place_counts, koblitz_elliptic_lpoly, poly_mul};

    #[test]
    fn test_worker_seeds_are_disjoint() {
        let mut seen = std::collections::HashSet::new();
        for tid in 0..NUM_WORKERS {
            let mut rng = SplitMix64::new(worker_seed(2026122501, tid));
            for _ in 0..16 {
                assert!(seen.insert(rng.next_u64()), "worker stream collision!");
            }
        }
    }

    #[test]
    fn test_field_tower_and_frobenius_orbit_completeness() {
        let tower = FieldTower::new(15);
        for k in 1usize..=15 {
            let mut total = 0usize;
            for d in 1usize..=k {
                if k.is_multiple_of(d) {
                    total += d * tower.get(d).places.len();
                }
            }
            assert_eq!(total, 1usize << k, "orbit sum mismatch at k={k}");
        }
    }

    #[test]
    fn test_koblitz_weil_polynomials_and_a7_splitting() {
        for &n in &[5usize, 7, 11, 13] {
            for a in 0..=1u8 {
                let le = koblitz_elliptic_lpoly(a);
                let lw = weil_restriction_lpoly(a, n);
                let la = trace_zero_lpoly(a, n);
                assert_eq!(la.len(), 2 * (n - 1) + 1);
                assert_eq!(la[0], 1);
                assert_eq!(la[2 * (n - 1)], 1i128 << (n - 1));
                assert_eq!(poly_mul(&le, &la), lw);
            }
        }
        // Check explicit A_7 splitting into B7a * B7b for both signs
        let b7a_e0 = vec![1, -4, 9, -15, 18, -16, 8];
        let b7b_e0 = vec![1, 3, 2, -1, 4, 12, 8];
        assert_eq!(poly_mul(&b7a_e0, &b7b_e0), trace_zero_lpoly(0, 7));

        let b7a_e1 = vec![1, -3, 2, 1, 4, -12, 8];
        let b7b_e1 = vec![1, 4, 9, 15, 18, 16, 8];
        assert_eq!(poly_mul(&b7a_e1, &b7b_e1), trace_zero_lpoly(1, 7));

        // E_1 exact-genus place-count obstruction: N_1 = 4 > 2 = N_2 for all n >= 3
        for &n in &[5usize, 7, 11, 13] {
            let c1 = counts_from_lpoly(&trace_zero_lpoly(1, n), 2);
            assert_eq!(c1[0], 4);
            assert_eq!(c1[1], 2);
            assert!(c1[1] < c1[0]);
        }
    }

    #[test]
    fn test_planted_exact_weil_divisibility() {
        let cofactor_deg2 = vec![1, -1, 2]; // elliptic curve E_1
        let cofactor_deg4 = vec![1, -1, 1, -2, 4]; // genus-2 Weil poly
        for &n in &[5usize, 7, 11, 13] {
            for a in 0..=1u8 {
                let la = trace_zero_lpoly(a, n);
                assert!(poly_divides(&la, &la));
                let prod2 = poly_mul(&la, &cofactor_deg2);
                assert!(poly_divides(&la, &prod2));
                let mut perturbed = prod2.clone();
                perturbed[3] += 1;
                assert!(!poly_divides(&la, &perturbed));
                let prod4 = poly_mul(&la, &cofactor_deg4);
                assert!(poly_divides(&la, &prod4));
                let mut perturbed4 = prod4.clone();
                perturbed4[5] -= 1;
                assert!(!poly_divides(&la, &perturbed4));
            }
        }
    }

    #[test]
    fn test_n7_known_witness_from_torelli_toy() {
        // Witness from 10-torelli-toy/README.md for E_0:
        // h = x^7 + x^5 + x^4 + x^3 + 1, f = x^15 + x^6 + x^4 + 1
        let h: u64 = (1 << 7) | (1 << 5) | (1 << 4) | (1 << 3) | 1;
        let f: u64 = (1 << 15) | (1 << 6) | (1 << 4) | 1;
        assert!(is_smooth_hyper(h, f, 7));
        let tower = FieldTower::new(10);
        let counts = count_hyper_full(h, f, 7, &tower);
        let lpoly = lpoly_from_counts(&counts).expect("valid L-poly");
        assert_eq!(lpoly, weil_restriction_lpoly(0, 7));
        assert!(poly_divides(&trace_zero_lpoly(0, 7), &lpoly));
        // Independent brute-force verification at k = 8, 9, 10 matches README (257, 513, 1025)!
        assert_eq!(count_hyper_bruteforce(h, f, 7, tower.get(8)), 257);
        assert_eq!(count_hyper_bruteforce(h, f, 7, tower.get(9)), 513);
        assert_eq!(count_hyper_bruteforce(h, f, 7, tower.get(10)), 1025);
    }

    #[test]
    fn test_hyper_frobenius_vs_bruteforce_and_next_field_prediction() {
        let tower = FieldTower::new(15);
        let mut rng = SplitMix64::new(0xCAFE_BABE_1234);
        for &g in &[4usize, 7, 10, 11, 12, 13, 14] {
            for _ in 0..3 {
                let (h, f) = sample_smooth_hyper(g, &mut rng);
                let counts = count_hyper_full(h, f, g, &tower);
                // Direct brute-force parity for k = 1..=g.min(10)
                for k in 1..=g.min(10) {
                    assert_eq!(
                        counts[k - 1],
                        count_hyper_bruteforce(h, f, g, tower.get(k)),
                        "hyper brute-force mismatch at g={g}, k={k}"
                    );
                }
                // Build L_C(T) from k=1..g and verify prediction of N_{g+1} against brute force!
                let lpoly = lpoly_from_counts(&counts).expect("valid integer L-poly");
                assert!(has_valid_place_counts(&lpoly));
                let pred = counts_from_lpoly(&lpoly, g + 1);
                let actual_next = count_hyper_bruteforce(h, f, g, tower.get(g + 1));
                assert_eq!(
                    pred[g], actual_next,
                    "hyper N_{{g+1}} prediction mismatch at g={g}"
                );
            }
        }
    }

    #[test]
    fn test_trigonal_frobenius_vs_bruteforce_and_next_field_prediction() {
        let tower = FieldTower::new(13);
        let mut rng = SplitMix64::new(0xBEEF_F00D_5678);
        for &g in &[10usize, 11, 12] {
            for _ in 0..5 {
                let c = TrigonalCurve::sample_smooth(g, &mut rng);
                let counts = c.count_full(g, &tower);
                // Direct brute-force parity for k = 1..=8
                for k in 1..=8 {
                    assert_eq!(
                        counts[k - 1],
                        c.count_bruteforce(tower.get(k), tower.get(1)),
                        "trigonal brute-force mismatch at g={g}, k={k}"
                    );
                }
                // Build L_C(T) from k=1..g and verify prediction of N_{g+1} against count_full(g+1)!
                let lpoly = lpoly_from_counts(&counts).expect("valid integer trigonal L-poly");
                assert!(has_valid_place_counts(&lpoly));
                let pred = counts_from_lpoly(&lpoly, g + 1);
                let actual = c.count_full(g + 1, &tower);
                assert_eq!(
                    pred[g], actual[g],
                    "trigonal N_{{g+1}} prediction mismatch at g={g} (s0={}, is_f3={})",
                    c.s0, c.is_f3
                );
            }
        }
    }
}
