#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use prime_coppersmith_semaev::coppersmith::{
    eval_s3_raw_mod_p, eval_s3_sym_mod_p, exact_higher_arity_audit, solve_s3_raw_coppersmith,
    solve_s3_sym_coppersmith, test_s4_sym_lll_t1,
};
use prime_coppersmith_semaev::e2e_ic::{ols_slope_intercept, solve_ic_e2e_ideal_oracle};
use prime_coppersmith_semaev::ec::{generate_prime_order_curve, pollard_rho_w16, Curve, Point};
use prime_coppersmith_semaev::poly_fq::SplitMix64;

/// Minimal zero-dep JSON seed extractor for `SEEDS.json`.
fn extract_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = json.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
    let after = &json[pos + needle.len()..];
    let colon = after.find(':').unwrap();
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end].parse::<u64>().unwrap()
}

/// Sample a planted decomposition `Q = P1 + P2` with `x1, x2` near the upper half of `[1..X]`
/// so the root sits genuinely near the Coppersmith box boundary (not trivially at `x = 1, 2`).
fn sample_planted_pair(curve: &Curve, x_bound: u64, rng: &mut SplitMix64) -> (u64, u64, u64) {
    let xb = x_bound.max(6);
    let mut pool: Vec<Point> = Vec::new();
    let lo = (xb / 2).max(1);
    let mut x = xb;
    while x >= lo && pool.len() < 48 {
        if let Some(pt) = curve.lift_x(x) {
            pool.push(pt);
        }
        if x == 1 {
            break;
        }
        x -= 1;
    }
    if pool.len() < 2 {
        pool.clear();
        for cx in 1..=xb {
            if let Some(pt) = curve.lift_x(cx) {
                pool.push(pt);
            }
        }
    }
    assert!(pool.len() >= 2, "not enough points in [1..{xb}]");
    for _ in 0..64 {
        let i = rng.next_range(pool.len() as u64) as usize;
        let mut j = rng.next_range(pool.len() as u64) as usize;
        if j == i {
            j = (i + 1) % pool.len();
        }
        let p1 = pool[i];
        let p2 = pool[j];
        let p2_signed = if (rng.next_u64() & 1) == 0 {
            p2
        } else {
            curve.neg(p2)
        };
        if let Point::Affine(xq, _) = curve.add(p1, p2_signed) {
            if xq != 0 {
                let Point::Affine(x1, _) = p1 else { unreachable!() };
                let Point::Affine(x2, _) = p2 else { unreachable!() };
                let (a, b) = if x1 <= x2 { (x1, x2) } else { (x2, x1) };
                return (a, b, xq);
            }
        }
    }
    panic!("failed to sample planted pair");
}

fn sample_planted_triple(curve: &Curve, x_bound: u64, rng: &mut SplitMix64) -> (u64, u64, u64, u64) {
    let xb = x_bound.max(10);
    let mut pool: Vec<Point> = Vec::new();
    let lo = (xb / 2).max(1);
    let mut x = xb;
    while x >= lo && pool.len() < 48 {
        if let Some(pt) = curve.lift_x(x) {
            pool.push(pt);
        }
        if x == 1 {
            break;
        }
        x -= 1;
    }
    if pool.len() < 3 {
        pool.clear();
        for cx in 1..=xb {
            if let Some(pt) = curve.lift_x(cx) {
                pool.push(pt);
            }
        }
    }
    for _ in 0..64 {
        let i = rng.next_range(pool.len() as u64) as usize;
        let j = (i + 1 + rng.next_range((pool.len() - 1) as u64) as usize) % pool.len();
        let k = (j + 1 + rng.next_range((pool.len() - 1) as u64) as usize) % pool.len();
        if i == j || j == k || i == k {
            continue;
        }
        let s12 = curve.add(pool[i], pool[j]);
        if let Point::Affine(xq, _) = curve.add(s12, pool[k]) {
            if xq != 0 {
                let Point::Affine(x1, _) = pool[i] else { unreachable!() };
                let Point::Affine(x2, _) = pool[j] else { unreachable!() };
                let Point::Affine(x3, _) = pool[k] else { unreachable!() };
                return (x1, x2, x3, xq);
            }
        }
    }
    panic!("failed to sample planted triple");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = PathBuf::from("SEEDS.json");
    let mut out_path = PathBuf::from("results.json");
    let mut i = 1usize;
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
            other => panic!("unknown flag: {other}"),
        }
        i += 1;
    }

    let t_start = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("failed to read SEEDS.json");

    let seed_p1_curves = extract_u64_field(&seeds_text, "panel1_curve_gen");
    let seed_p1_targets = extract_u64_field(&seeds_text, "panel1_planted_targets");
    let seed_p1_cz = extract_u64_field(&seeds_text, "panel1_cz_roots");
    let seed_p2_s4 = extract_u64_field(&seeds_text, "panel2_s4_targets");
    let seed_p2_e2e_curves = extract_u64_field(&seeds_text, "panel2_e2e_curve_gen");
    let seed_p2_e2e_targets = extract_u64_field(&seeds_text, "panel2_e2e_targets");
    let seed_p2_rho = extract_u64_field(&seeds_text, "panel2_rho_walks");
    let seed_p2_ic = extract_u64_field(&seeds_text, "panel2_ic_trials");
    let max_lll_swaps = extract_u64_field(&seeds_text, "max_lll_swaps") as usize;

    let mut rng_p1_curves = SplitMix64::new(seed_p1_curves);
    let mut rng_p1_targets = SplitMix64::new(seed_p1_targets);
    let mut rng_p1_cz = SplitMix64::new(seed_p1_cz);
    let mut rng_p2_s4 = SplitMix64::new(seed_p2_s4);
    let mut rng_p2_e2e_curves = SplitMix64::new(seed_p2_e2e_curves);
    let mut rng_p2_e2e_targets = SplitMix64::new(seed_p2_e2e_targets);
    let mut rng_p2_rho = SplitMix64::new(seed_p2_rho);
    let mut rng_p2_ic = SplitMix64::new(seed_p2_ic);

    // =========================================================================
    // PANEL 1: Live Bivariate Coppersmith / Howgrave-Graham LLL (28..40b)
    // =========================================================================
    let p1_bits = [28u32, 32, 36, 40];
    let delta_grid = [0.08f64, 0.10, 0.115, 0.13, 0.145, 0.165, 0.20, 0.25, 0.34, 0.45];
    let mut p1_curves: Vec<Curve> = Vec::new();
    for &bits in &p1_bits {
        for c_idx in 0..3 {
            let is_j0 = c_idx == 2;
            p1_curves.push(generate_prime_order_curve(bits, is_j0, &mut rng_p1_curves));
        }
    }

    // Pre-generate deterministic per-curve planted tasks before spawning worker threads
    // so parallel execution is 100% deterministic and reproducible.
    struct DeltaTask {
        d_idx: usize,
        x_bound: u64,
        pair0: (u64, u64, u64),
        pair1: (u64, u64, u64),
    }
    struct CurveTask {
        curve: Curve,
        cz_seed: u64,
        deltas: Vec<DeltaTask>,
    }
    let mut curve_tasks: Vec<CurveTask> = Vec::with_capacity(p1_curves.len());
    let mut s3_identity_checks = 0usize;
    for curve in &p1_curves {
        let cz_seed = rng_p1_cz.next_u64();
        let mut deltas = Vec::with_capacity(delta_grid.len());
        for (d_idx, &delta) in delta_grid.iter().enumerate() {
            let x_bound = ((curve.p as f64).powf(delta).floor() as u64).max(6);
            let pair0 = sample_planted_pair(curve, x_bound, &mut rng_p1_targets);
            let pair1 = sample_planted_pair(curve, x_bound, &mut rng_p1_targets);
            for &(x1, x2, xq) in &[pair0, pair1] {
                assert_eq!(eval_s3_raw_mod_p(curve.p, curve.a, curve.b, x1, x2, xq), 0);
                assert_eq!(
                    eval_s3_sym_mod_p(curve.p, curve.a, curve.b, x1 + x2, x1 * x2, xq),
                    0
                );
                s3_identity_checks += 1;
            }
            deltas.push(DeltaTask {
                d_idx,
                x_bound,
                pair0,
                pair1,
            });
        }
        curve_tasks.push(CurveTask {
            curve: curve.clone(),
            cz_seed,
            deltas,
        });
    }

    // Aggregators: (form, t, delta_idx) -> stats
    #[derive(Default)]
    struct CellAgg {
        trials: usize,
        recovered: usize,
        verified: usize,
        zero_poly_hits: usize,
        sum_norm_ratio_log2: f64,
        sum_swaps: u64,
        sum_ops: u64,
        sum_wall_us: u64,
        dim: usize,
        delta_hg_theory: f64,
    }

    let per_curve_results: Vec<BTreeMap<(&'static str, usize, usize), CellAgg>> =
        std::thread::scope(|s| {
            let handles: Vec<_> = curve_tasks
                .iter()
                .map(|task| {
                    s.spawn(move || {
                        let mut local_agg: BTreeMap<(&'static str, usize, usize), CellAgg> =
                            BTreeMap::new();
                        let mut local_cz = SplitMix64::new(task.cz_seed);
                        let curve = &task.curve;
                        for dt in &task.deltas {
                            let d_idx = dt.d_idx;
                            let x_bound = dt.x_bound;
                            let pair0 = dt.pair0;
                            let pair1 = dt.pair1;
                            for &t in &[2usize, 3, 4] {
                                let pairs: &[(u64, u64, u64)] =
                                    if t == 4 { &[pair0] } else { &[pair0, pair1] };
                                for &(x1, x2, xq) in pairs {
                                    let r = solve_s3_sym_coppersmith(
                                        curve,
                                        xq,
                                        x_bound,
                                        t,
                                        Some((x1, x2)),
                                        max_lll_swaps,
                                        &mut local_cz,
                                    );
                                    let agg = local_agg.entry(("s3_sym", t, d_idx)).or_default();
                                    agg.trials += 1;
                                    agg.recovered += usize::from(r.recovered);
                                    agg.verified += usize::from(r.verified_on_curve);
                                    agg.zero_poly_hits += usize::from(r.zero_polys_top4 >= 2);
                                    agg.sum_norm_ratio_log2 += r.norm_ratio_log2;
                                    agg.sum_swaps += r.lll_swaps as u64;
                                    agg.sum_ops += r.lll_ops;
                                    agg.sum_wall_us += r.wall_us;
                                    agg.dim = r.dim;
                                    agg.delta_hg_theory = r.delta_hg_theory;
                                }
                            }
                            for &t in &[1usize, 2, 3] {
                                if t == 3 && (curve.bits < 32 || curve.family == "j0") {
                                    continue;
                                }
                                let (x1, x2, xq) = pair0;
                                let r = solve_s3_raw_coppersmith(
                                    curve,
                                    xq,
                                    x_bound,
                                    t,
                                    Some((x1, x2)),
                                    max_lll_swaps,
                                    &mut local_cz,
                                );
                                let agg = local_agg.entry(("s3_raw", t, d_idx)).or_default();
                                agg.trials += 1;
                                agg.recovered += usize::from(r.recovered);
                                agg.verified += usize::from(r.verified_on_curve);
                                agg.zero_poly_hits += usize::from(r.zero_polys_top4 >= 2);
                                agg.sum_norm_ratio_log2 += r.norm_ratio_log2;
                                agg.sum_swaps += r.lll_swaps as u64;
                                agg.sum_ops += r.lll_ops;
                                agg.sum_wall_us += r.wall_us;
                                agg.dim = r.dim;
                                agg.delta_hg_theory = r.delta_hg_theory;
                            }
                        }
                        local_agg
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });

    let mut p1_agg: BTreeMap<(&'static str, usize, usize), CellAgg> = BTreeMap::new();
    let mut p1_total_runs = 0usize;
    let mut p1_total_recovered_verified = 0usize;
    let mut p1_total_recovered = 0usize;
    for local in per_curve_results {
        for (key, la) in local {
            p1_total_runs += la.trials;
            p1_total_recovered += la.recovered;
            p1_total_recovered_verified += la.verified;
            let agg = p1_agg.entry(key).or_default();
            agg.trials += la.trials;
            agg.recovered += la.recovered;
            agg.verified += la.verified;
            agg.zero_poly_hits += la.zero_poly_hits;
            agg.sum_norm_ratio_log2 += la.sum_norm_ratio_log2;
            agg.sum_swaps += la.sum_swaps;
            agg.sum_ops += la.sum_ops;
            agg.sum_wall_us += la.sum_wall_us;
            agg.dim = la.dim;
            agg.delta_hg_theory = la.delta_hg_theory;
        }
    }

    // =========================================================================
    // PANEL 2A: Higher-Arity S_{m+1}^sym Exact Bounds & Live S_4^sym Audit
    // =========================================================================
    let higher_arity_rows = exact_higher_arity_audit(&[2, 3, 4, 5], &[1, 2, 3, 4, 6, 10, 50]);
    let s4_deltas = [0.04f64, 0.08, 0.15, 0.25];
    let mut s4_live_rows = Vec::new();
    // Use first curve of each Panel 1 bit-length (28, 32, 36, 40b)
    for b_idx in 0..4 {
        let curve = &p1_curves[b_idx * 3];
        for &delta in &s4_deltas {
            let x_bound = ((curve.p as f64).powf(delta).floor() as u64).max(10);
            let (x1, x2, x3, xq) = sample_planted_triple(curve, x_bound, &mut rng_p2_s4);
            let res = test_s4_sym_lll_t1(
                curve,
                (x1, x2, x3),
                xq,
                x_bound,
                delta,
                max_lll_swaps,
                &mut rng_p2_s4,
            );
            s4_live_rows.push(res);
        }
    }

    // =========================================================================
    // PANEL 2B: Matched End-to-End 14..20b Solves (Pollard Rho vs S_3^sym IC)
    // =========================================================================
    let e2e_bits = [14u32, 15, 16, 17, 18, 19, 20];
    let ic_deltas = [0.25f64, 0.30, 1.0 / 3.0];
    let mut e2e_curves: Vec<Curve> = Vec::new();
    for &bits in &e2e_bits {
        for c_idx in 0..4 {
            let is_j0 = c_idx == 3;
            e2e_curves.push(generate_prime_order_curve(bits, is_j0, &mut rng_p2_e2e_curves));
        }
    }

    #[derive(Default)]
    struct BitBench {
        rho_solves: usize,
        rho_verified: usize,
        rho_ops_sum: f64,
        rho_s_sum: f64,
        rho_log2_n_sum: f64,
        rho_wall_us_sum: u64,
        lll_sample_ops_sum: f64,
        lll_sample_wall_us_sum: f64,
        lll_samples: usize,
    }
    let mut rho_by_bits: BTreeMap<u32, BitBench> = BTreeMap::new();
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;

    // IC stats keyed by (delta_label, bits)
    #[derive(Default)]
    struct IcBitAgg {
        solves: usize,
        verified: usize,
        calls_sum: f64,
        first_cycle_calls_sum: f64,
        log2_p_sum: f64,
        fb_size_sum: f64,
        rels_sum: f64,
        wall_us_sum: u64,
    }
    let mut ic_agg: BTreeMap<(&'static str, u32), IcBitAgg> = BTreeMap::new();
    let mut total_ic_solves = 0usize;
    let mut total_ic_verified = 0usize;

    for curve in &e2e_curves {
        let b_entry = rho_by_bits.entry(curve.bits).or_default();
        // 2 scalar-blind targets for matched W=16 Pollard rho
        let mut targets = Vec::new();
        for _ in 0..2 {
            let secret = 2 + rng_p2_e2e_targets.next_range(curve.order - 3);
            let q = curve.mul(curve.generator, secret);
            targets.push(q);
            let t0 = Instant::now();
            let r = pollard_rho_w16(curve, q, &mut rng_p2_rho);
            let w_us = t0.elapsed().as_micros() as u64;
            total_rho_solves += 1;
            total_rho_verified += usize::from(r.verified);
            b_entry.rho_solves += 1;
            b_entry.rho_verified += usize::from(r.verified);
            b_entry.rho_ops_sum += r.group_ops as f64;
            b_entry.rho_s_sum += r.s_rho;
            b_entry.rho_log2_n_sum += (curve.order as f64).log2();
            b_entry.rho_wall_us_sum += w_us;
        }

        // Measure 2 live S_3^sym (t=2) LLL oracle calls per curve for true per-call LLL pricing
        let x_sample = ((curve.p as f64).powf(0.25).floor() as u64).max(6);
        for &q_pt in &targets {
            if let Point::Affine(xq, _) = q_pt {
                let r_lll = solve_s3_sym_coppersmith(
                    curve,
                    xq,
                    x_sample,
                    2,
                    None,
                    max_lll_swaps,
                    &mut rng_p1_cz,
                );
                b_entry.lll_sample_ops_sum += r_lll.lll_ops as f64;
                b_entry.lll_sample_wall_us_sum += r_lll.wall_us as f64;
                b_entry.lll_samples += 1;
            }
        }

        // Exact verified E2E S_3^sym IC across delta in {0.25, 0.30, 1/3} (and 0.20 for bits <= 18)
        let q0 = targets[0];
        let delta_specs: &[(&'static str, f64, u32)] = &[
            ("0.200", 0.20, 18),
            ("0.250", ic_deltas[0], 20),
            ("0.300", ic_deltas[1], 20),
            ("0.333", ic_deltas[2], 20),
        ];
        for &(d_lbl, delta_val, max_b) in delta_specs {
            if curve.bits > max_b {
                continue;
            }
            let r_ic = solve_ic_e2e_ideal_oracle(curve, q0, delta_val, &mut rng_p2_ic);
            total_ic_solves += 1;
            total_ic_verified += usize::from(r_ic.verified);
            let e = ic_agg.entry((d_lbl, curve.bits)).or_default();
            e.solves += 1;
            e.verified += usize::from(r_ic.verified);
            e.calls_sum += r_ic.oracle_calls as f64;
            e.first_cycle_calls_sum += r_ic.first_cycle_calls as f64;
            e.log2_p_sum += (curve.p as f64).log2();
            e.fb_size_sum += r_ic.fb_size as f64;
            e.rels_sum += r_ic.relations_used as f64;
            e.wall_us_sum += r_ic.wall_us;
        }
    }

    // Fit OLS log2(ops) vs exact mean log2(N) / log2(p) for Pollard rho and each IC delta
    let mut rho_xs = Vec::new();
    let mut rho_ys = Vec::new();
    for st in rho_by_bits.values() {
        rho_xs.push(st.rho_log2_n_sum / (st.rho_solves as f64));
        rho_ys.push((st.rho_ops_sum / (st.rho_solves as f64)).log2());
    }
    let (rho_ols_slope, rho_ols_intercept) = ols_slope_intercept(&rho_xs, &rho_ys);
    let rho_ops30_log2 = rho_ols_intercept + rho_ols_slope * 30.0;

    let mut ic_ols_summary: Vec<(&'static str, f64, f64, f64, f64)> = Vec::new();
    for &(d_lbl, delta_val) in &[
        ("0.200", 0.20),
        ("0.250", 0.25),
        ("0.300", 0.30),
        ("0.333", 1.0 / 3.0),
    ] {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for &bits in &e2e_bits {
            if let Some(st) = ic_agg.get(&(d_lbl, bits)) {
                xs.push(st.log2_p_sum / (st.solves as f64));
                ys.push((st.calls_sum / (st.solves as f64)).log2());
            }
        }
        let (sl, icp) = ols_slope_intercept(&xs, &ys);
        let ops30_log2 = icp + sl * 30.0;
        ic_ols_summary.push((d_lbl, delta_val, sl, icp, ops30_log2));
    }

    let wall_s = t_start.elapsed().as_secs_f64();

    // Compute Panel 1 headline metrics
    let pos_t2 = &p1_agg[&("s3_sym", 2, 0)];
    let pos_t3 = &p1_agg[&("s3_sym", 3, 0)];
    let pos_t4 = &p1_agg[&("s3_sym", 4, 0)];
    let sym_pos_ctrl_rate = ((pos_t2.recovered + pos_t3.recovered + pos_t4.recovered) as f64)
        / ((pos_t2.trials + pos_t3.trials + pos_t4.trials) as f64);

    let mut sym_ge_0165_rec = 0usize;
    let mut sym_ge_0165_trials = 0usize;
    for &t in &[2usize, 3, 4] {
        for d_idx in 5..delta_grid.len() {
            let a = &p1_agg[&("s3_sym", t, d_idx)];
            sym_ge_0165_rec += a.recovered;
            sym_ge_0165_trials += a.trials;
        }
    }

    let mut raw_ge_0145_rec = 0usize;
    let mut raw_ge_0145_trials = 0usize;
    for &t in &[1usize, 2, 3] {
        for d_idx in 4..delta_grid.len() {
            if let Some(a) = p1_agg.get(&("s3_raw", t, d_idx)) {
                raw_ge_0145_rec += a.recovered;
                raw_ge_0145_trials += a.trials;
            }
        }
    }

    let s4_all_monic = s4_live_rows.iter().all(|r| r.coeff_e3_pow4 == 1);
    let s4_all_35_nz = s4_live_rows.iter().all(|r| r.nonzero_monomials == 35);
    let s4_all_res_zero = s4_live_rows.iter().all(|r| r.heldout_residuals_zero);
    let s4_all_planted_zero = s4_live_rows.iter().all(|r| r.planted_s4_zero_mod_p);
    let s4_total_zero_polys: usize = s4_live_rows.iter().map(|r| r.zero_polys_top5).sum();

    let avg_lll_ops_per_call: f64 = {
        let mut s_ops = 0.0;
        let mut s_n = 0usize;
        for st in rho_by_bits.values() {
            s_ops += st.lll_sample_ops_sum;
            s_n += st.lll_samples;
        }
        s_ops / (s_n.max(1) as f64)
    };
    let avg_lll_wall_us_per_call: f64 = {
        let mut s_w = 0.0;
        let mut s_n = 0usize;
        for st in rho_by_bits.values() {
            s_w += st.lll_sample_wall_us_sum;
            s_n += st.lll_samples;
        }
        s_w / (s_n.max(1) as f64)
    };

    // Emit clean, structured JSON
    let mut json = String::with_capacity(65_536);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-COPPERSMITH-SEMAEV-ROOTS-20261225\",\n");
    json.push_str(&format!("  \"wall_s\": {wall_s:.4},\n"));

    // Panel 1 summary
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p1_curves.len()));
    json.push_str(&format!("    \"total_coppersmith_runs\": {p1_total_runs},\n"));
    json.push_str(&format!("    \"total_recovered\": {p1_total_recovered},\n"));
    json.push_str(&format!(
        "    \"total_recovered_verified\": {p1_total_recovered_verified},\n"
    ));
    json.push_str(&format!("    \"s3_identity_checks\": {s3_identity_checks},\n"));
    json.push_str(&format!(
        "    \"s3_sym_pos_control_rate\": {sym_pos_ctrl_rate:.6},\n"
    ));
    json.push_str(&format!(
        "    \"s3_sym_ge_0165_recovered\": {sym_ge_0165_rec},\n"
    ));
    json.push_str(&format!(
        "    \"s3_sym_ge_0165_trials\": {sym_ge_0165_trials},\n"
    ));
    json.push_str(&format!(
        "    \"s3_raw_ge_0145_recovered\": {raw_ge_0145_rec},\n"
    ));
    json.push_str(&format!(
        "    \"s3_raw_ge_0145_trials\": {raw_ge_0145_trials}\n"
    ));
    json.push_str("  },\n");

    // Panel 1 cells
    json.push_str("  \"panel1_cells\": [\n");
    let cell_count = p1_agg.len();
    for (idx, ((form, t, d_idx), agg)) in p1_agg.iter().enumerate() {
        let delta = delta_grid[*d_idx];
        let rec_rate = (agg.recovered as f64) / (agg.trials as f64);
        let zpoly_rate = (agg.zero_poly_hits as f64) / (agg.trials as f64);
        let mean_nr = agg.sum_norm_ratio_log2 / (agg.trials as f64);
        let mean_swaps = (agg.sum_swaps as f64) / (agg.trials as f64);
        let mean_ops = (agg.sum_ops as f64) / (agg.trials as f64);
        let mean_wall_us = (agg.sum_wall_us as f64) / (agg.trials as f64);
        let comma = if idx + 1 < cell_count { "," } else { "" };
        json.push_str(&format!(
            "    {{\"form\": \"{form}\", \"t\": {t}, \"dim\": {}, \"delta\": {delta:.4}, \"delta_hg_theory\": {:.6}, \"trials\": {}, \"recovered\": {}, \"verified\": {}, \"recovery_rate\": {rec_rate:.6}, \"zero_poly2_rate\": {zpoly_rate:.6}, \"mean_norm_ratio_log2\": {mean_nr:.4}, \"mean_lll_swaps\": {mean_swaps:.2}, \"mean_lll_ops\": {mean_ops:.2}, \"mean_wall_us\": {mean_wall_us:.2}}}{comma}\n",
            agg.dim, agg.delta_hg_theory, agg.trials, agg.recovered, agg.verified
        ));
    }
    json.push_str("  ],\n");

    // Panel 2A higher-arity exact bounds
    json.push_str("  \"panel2a_higher_arity\": [\n");
    for (idx, r) in higher_arity_rows.iter().enumerate() {
        let comma = if idx + 1 < higher_arity_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"m\": {}, \"d_semaev\": {}, \"t\": {}, \"dim\": \"{}\", \"delta_hg_num\": \"{}\", \"delta_hg_den\": \"{}\", \"delta_hg_val\": {:.8}, \"delta_hg_asymp\": {:.8}, \"delta_uniq\": {:.8}, \"delta_subrho\": {:.8}, \"gap_ratio\": {:.4}, \"best_ic_exponent\": {:.8}}}{comma}\n",
            r.m, r.d_semaev, r.t, r.dim_str, r.delta_hg_num, r.delta_hg_den,
            r.delta_hg_val, r.delta_hg_asymp, r.delta_uniq, r.delta_subrho,
            r.gap_ratio_subrho_over_hg, r.best_ic_exponent
        ));
    }
    json.push_str("  ],\n");

    // Panel 2A live S_4^sym
    json.push_str("  \"panel2a_s4_summary\": {\n");
    json.push_str(&format!("    \"total_instances\": {},\n", s4_live_rows.len()));
    json.push_str(&format!("    \"all_35_nonzero\": {s4_all_35_nz},\n"));
    json.push_str(&format!("    \"all_monic_e3_pow4\": {s4_all_monic},\n"));
    json.push_str(&format!("    \"all_heldout_residuals_zero\": {s4_all_res_zero},\n"));
    json.push_str(&format!("    \"all_planted_zero_mod_p\": {s4_all_planted_zero},\n"));
    json.push_str(&format!("    \"total_zero_polys_top5\": {s4_total_zero_polys}\n"));
    json.push_str("  },\n");

    json.push_str("  \"panel2a_s4_rows\": [\n");
    for (idx, r) in s4_live_rows.iter().enumerate() {
        let comma = if idx + 1 < s4_live_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"bits\": {}, \"delta\": {:.4}, \"dim\": {}, \"nonzero_monomials\": {}, \"coeff_e3_pow4\": {}, \"heldout_residuals_zero\": {}, \"planted_s4_zero_mod_p\": {}, \"norm_ratio_log2\": {:.4}, \"zero_polys_top5\": {}, \"lll_swaps\": {}, \"wall_us\": {}}}{comma}\n",
            r.bits, r.delta, r.dim, r.nonzero_monomials, r.coeff_e3_pow4,
            r.heldout_residuals_zero, r.planted_s4_zero_mod_p, r.norm_ratio_log2,
            r.zero_polys_top5, r.lll_swaps, r.wall_us
        ));
    }
    json.push_str("  ],\n");

    // Panel 2B summary
    json.push_str("  \"panel2b_summary\": {\n");
    json.push_str(&format!("    \"e2e_curves\": {},\n", e2e_curves.len()));
    json.push_str(&format!("    \"total_rho_solves\": {total_rho_solves},\n"));
    json.push_str(&format!("    \"total_rho_verified\": {total_rho_verified},\n"));
    json.push_str(&format!("    \"rho_ols_slope\": {rho_ols_slope:.6},\n"));
    json.push_str(&format!("    \"rho_ols_intercept\": {rho_ols_intercept:.6},\n"));
    json.push_str(&format!("    \"rho_ops30_log2\": {rho_ops30_log2:.4},\n"));
    json.push_str(&format!("    \"total_ic_solves\": {total_ic_solves},\n"));
    json.push_str(&format!("    \"total_ic_verified\": {total_ic_verified},\n"));
    json.push_str(&format!("    \"avg_lll_t2_ops_per_call\": {avg_lll_ops_per_call:.2},\n"));
    json.push_str(&format!("    \"avg_lll_t2_wall_us_per_call\": {avg_lll_wall_us_per_call:.2}\n"));
    json.push_str("  },\n");

    json.push_str("  \"panel2b_rho_by_bits\": [\n");
    let rb_len = rho_by_bits.len();
    for (idx, (&bits, st)) in rho_by_bits.iter().enumerate() {
        let comma = if idx + 1 < rb_len { "," } else { "" };
        let mean_ops = st.rho_ops_sum / (st.rho_solves as f64);
        let mean_s = st.rho_s_sum / (st.rho_solves as f64);
        let mean_w = (st.rho_wall_us_sum as f64) / (st.rho_solves as f64);
        let mean_lll_ops = st.lll_sample_ops_sum / (st.lll_samples.max(1) as f64);
        let mean_lll_us = st.lll_sample_wall_us_sum / (st.lll_samples.max(1) as f64);
        json.push_str(&format!(
            "    {{\"bits\": {bits}, \"solves\": {}, \"verified\": {}, \"mean_group_ops\": {mean_ops:.2}, \"mean_s_rho\": {mean_s:.4}, \"mean_wall_us\": {mean_w:.2}, \"mean_lll_t2_ops\": {mean_lll_ops:.2}, \"mean_lll_t2_wall_us\": {mean_lll_us:.2}}}{comma}\n",
            st.rho_solves, st.rho_verified
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2b_ic_by_delta_bits\": [\n");
    let ic_len = ic_agg.len();
    for (idx, (&(d_lbl, bits), st)) in ic_agg.iter().enumerate() {
        let comma = if idx + 1 < ic_len { "," } else { "" };
        let mean_calls = st.calls_sum / (st.solves as f64);
        let mean_fc = st.first_cycle_calls_sum / (st.solves as f64);
        let mean_l2p = st.log2_p_sum / (st.solves as f64);
        let mean_fb = st.fb_size_sum / (st.solves as f64);
        let mean_rels = st.rels_sum / (st.solves as f64);
        let mean_w = (st.wall_us_sum as f64) / (st.solves as f64);
        json.push_str(&format!(
            "    {{\"delta_label\": \"{d_lbl}\", \"bits\": {bits}, \"mean_log2_p\": {mean_l2p:.4}, \"solves\": {}, \"verified\": {}, \"mean_oracle_calls\": {mean_calls:.2}, \"mean_first_cycle_calls\": {mean_fc:.2}, \"mean_fb_size\": {mean_fb:.2}, \"mean_relations\": {mean_rels:.2}, \"mean_wall_us\": {mean_w:.2}}}{comma}\n",
            st.solves, st.verified
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2b_ic_ols\": [\n");
    for (idx, &(d_lbl, d_val, sl, icp, ops30_l2)) in ic_ols_summary.iter().enumerate() {
        let comma = if idx + 1 < ic_ols_summary.len() { "," } else { "" };
        let theory_slope = 1.0 - d_val;
        let live_lll_ops30_log2 = ops30_l2 + avg_lll_ops_per_call.log2();
        json.push_str(&format!(
            "    {{\"delta_label\": \"{d_lbl}\", \"delta\": {d_val:.6}, \"theory_slope\": {theory_slope:.6}, \"ols_slope\": {sl:.6}, \"ols_intercept\": {icp:.6}, \"ideal_calls30_log2\": {ops30_l2:.4}, \"live_lll_ops30_log2\": {live_lll_ops30_log2:.4}}}{comma}\n"
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("failed to create output directory");
        }
    }
    fs::write(&out_path, &json).expect("failed to write results.json");

    eprintln!(
        "Wave 53C complete in {wall_s:.2}s | P1 runs={p1_total_runs} pos_ctrl={sym_pos_ctrl_rate:.3} sym>=0.165={sym_ge_0165_rec}/{sym_ge_0165_trials} raw>=0.145={raw_ge_0145_rec}/{raw_ge_0145_trials} | S4 zero_polys={s4_total_zero_polys} | Rho={total_rho_verified}/{total_rho_solves} (slope={rho_ols_slope:.4}) | IC={total_ic_verified}/{total_ic_solves}"
    );
}
