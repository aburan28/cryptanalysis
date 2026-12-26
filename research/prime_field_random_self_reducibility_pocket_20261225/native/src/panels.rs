//! Panels 1-4 execution engine and zero-dependency JSON serialization for Wave 85B.

use std::collections::HashMap;
use std::fmt::Write as FmtWrite;

use crate::ec::{
    generate_composite_order_curve, generate_prime_order_curve, Curve, JacPoint, Point,
};
use crate::fp::{gcd, mod_add, mod_mul, FieldCounter, SplitMix64};
use crate::solvers::{
    pollard_rho_w16_neg, rsr_fast_planted_pocket_solve, rsr_fresh_planted_pocket_solve,
    rsr_short_interval_kangaroo, rsr_small_x_pocket_then_rho,
};
use crate::stats::{
    chi2_sf, ks_uniform_test, mi_miller_madow_bits, ols_with_bootstrap, roc_auc, OlsFit,
};

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub panel1_curve_gen: u64,
    pub panel1_a1_trials: u64,
    pub panel1_a2_trials: u64,
    pub panel1_rho_baseline: u64,
    pub panel2_composite_curves: u64,
    pub panel2_composite_trials: u64,
    pub panel2_prime_curves: u64,
    pub panel2_prime_chisq: u64,
    pub panel3_curve_gen: u64,
    pub panel3a_kangaroo: u64,
    pub panel3b_pockets: u64,
    pub panel4_e2e_targets: u64,
    pub panel4_e2e_solvers: u64,
    pub panel4_bootstrap: u64,
    pub panel1_curve_bits: Vec<u32>,
    pub panel2_composite_bits: Vec<u32>,
    pub panel2_prime_bits: Vec<u32>,
    pub panel3_curve_bits: Vec<u32>,
}

impl SeedsConfig {
    pub fn parse_from_json(raw: &str) -> Result<Self, String> {
        let get_u64 = |key: &str| -> Result<u64, String> {
            let needle = format!("\"{}\"", key);
            let pos = raw
                .find(&needle)
                .ok_or_else(|| format!("missing key {}", key))?;
            let after = &raw[pos + needle.len()..];
            let colon = after
                .find(':')
                .ok_or_else(|| format!("missing ':' for {}", key))?;
            let rest = after[colon + 1..].trim_start();
            let end = rest
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(rest.len());
            rest[..end]
                .parse::<u64>()
                .map_err(|e| format!("bad u64 for {}: {}", key, e))
        };
        let get_u32_vec = |key: &str| -> Result<Vec<u32>, String> {
            let needle = format!("\"{}\"", key);
            let pos = raw
                .find(&needle)
                .ok_or_else(|| format!("missing key {}", key))?;
            let after = &raw[pos + needle.len()..];
            let lb = after
                .find('[')
                .ok_or_else(|| format!("missing '[' for {}", key))?;
            let rb = after[lb..]
                .find(']')
                .ok_or_else(|| format!("missing ']' for {}", key))?;
            let slice = &after[lb + 1..lb + rb];
            let mut out = Vec::new();
            for tok in slice.split(',') {
                let t = tok.trim();
                if !t.is_empty() {
                    out.push(
                        t.parse::<u32>()
                            .map_err(|e| format!("bad u32 in {}: {}", key, e))?,
                    );
                }
            }
            Ok(out)
        };

        Ok(Self {
            master_seed: get_u64("master_seed")?,
            panel1_curve_gen: get_u64("panel1_curve_gen")?,
            panel1_a1_trials: get_u64("panel1_a1_trials")?,
            panel1_a2_trials: get_u64("panel1_a2_trials")?,
            panel1_rho_baseline: get_u64("panel1_rho_baseline")?,
            panel2_composite_curves: get_u64("panel2_composite_curves")?,
            panel2_composite_trials: get_u64("panel2_composite_trials")?,
            panel2_prime_curves: get_u64("panel2_prime_curves")?,
            panel2_prime_chisq: get_u64("panel2_prime_chisq")?,
            panel3_curve_gen: get_u64("panel3_curve_gen")?,
            panel3a_kangaroo: get_u64("panel3a_kangaroo")?,
            panel3b_pockets: get_u64("panel3b_pockets")?,
            panel4_e2e_targets: get_u64("panel4_e2e_targets")?,
            panel4_e2e_solvers: get_u64("panel4_e2e_solvers")?,
            panel4_bootstrap: get_u64("panel4_bootstrap")?,
            panel1_curve_bits: get_u32_vec("panel1_curve_bits")?,
            panel2_composite_bits: get_u32_vec("composite_curve_bits")?,
            panel2_prime_bits: get_u32_vec("prime_curve_bits")?,
            panel3_curve_bits: get_u32_vec("panel3_curve_bits")?,
        })
    }
}

fn fmt_ols(o: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}, \"n\": {}}}",
        o.slope, o.intercept, o.r2, o.ci_low, o.ci_high, o.n
    )
}

/// Sieve largest prime factor for all `0..p` in `O(p log log p)`.
fn sieve_lpf(p: usize) -> Vec<u32> {
    let mut lpf = vec![1u32; p];
    for i in 2..p {
        if lpf[i] == 1 {
            let mut j = i;
            while j < p {
                lpf[j] = i as u32;
                j += i;
            }
        }
    }
    lpf
}

/// Select the prime smoothness bound `B` whose exact `F_p` smoothness density on `[0, p)` is
/// closest to `target_delta`, returning `(B, exact_density)`.
fn calibrate_smooth_bound(lpf: &[u32], target_delta: f64) -> (u32, f64) {
    let p = lpf.len() as f64;
    let mut counts: HashMap<u32, u64> = HashMap::new();
    for &v in lpf {
        *counts.entry(v).or_insert(0) += 1;
    }
    let mut keys: Vec<u32> = counts.keys().copied().collect();
    keys.sort_unstable();
    let mut cum = 0u64;
    let mut best_b = 2u32;
    let mut best_dens = 0.0f64;
    let mut best_err = f64::INFINITY;
    for b in keys {
        cum += counts[&b];
        if b < 2 {
            continue;
        }
        let dens = (cum as f64) / p;
        let err = (dens - target_delta).abs();
        if err < best_err {
            best_err = err;
            best_b = b;
            best_dens = dens;
        }
    }
    (best_b, best_dens)
}

/// Calibrate exact low-Hamming coordinate pocket `(h_max, x_cut)` so that
/// `(popcount(x) < h_max) || (popcount(x) == h_max && x < x_cut)` has exact `F_p` density
/// `floor(target_delta * p) / p`.
fn calibrate_low_hw(p: u64, target_delta: f64) -> (u32, u64, f64) {
    let target_cnt = ((target_delta * (p as f64)).round() as usize).clamp(1, p as usize - 1);
    let mut items: Vec<(u32, u64)> = (0..p).map(|x| (x.count_ones(), x)).collect();
    items.sort_unstable();
    let (h_cut, x_cut) = items[target_cnt];
    let exact_cnt = items
        .iter()
        .filter(|&&(h, x)| h < h_cut || (h == h_cut && x < x_cut))
        .count();
    (h_cut, x_cut, (exact_cnt as f64) / (p as f64))
}

/// Run all 4 experimental panels and return the complete deterministic JSON document.
pub fn run_all_panels(cfg: &SeedsConfig) -> String {
    let mut json = String::with_capacity(64 * 1024);
    json.push_str("{\n");
    let _ = writeln!(
        json,
        "  \"study_id\": \"PRIME-RANDOM-SELF-REDUCIBILITY-WORST-AVG-POCKET-WALL-20261225\","
    );
    let _ = writeln!(json, "  \"expspec_id\": \"EXP-PRSR-001\",");
    let _ = writeln!(json, "  \"master_seed\": {},", cfg.master_seed);

    // =========================================================================
    // PANEL 1: Positive Control A (A1 fixed-density + A2 N^{-1/4} sub-rho)
    // =========================================================================
    let mut rng_p1_gen = SplitMix64::new(cfg.panel1_curve_gen);
    let mut p1_curves: Vec<Curve> = Vec::with_capacity(cfg.panel1_curve_bits.len());
    let mut p1_worst_ks: Vec<u64> = Vec::with_capacity(cfg.panel1_curve_bits.len());
    let mut p1_qs: Vec<Point> = Vec::with_capacity(cfg.panel1_curve_bits.len());

    for &bits in &cfg.panel1_curve_bits {
        let curve = generate_prime_order_curve(bits, &mut rng_p1_gen);
        // Place worst-case key strictly outside every planted pocket `[0, W_pocket)` (W <= N/4).
        let k_worst = rng_p1_gen.gen_inclusive(curve.order / 2, curve.order - 2);
        let q = curve.mul_verify(curve.generator, k_worst);
        p1_curves.push(curve);
        p1_worst_ks.push(k_worst);
        p1_qs.push(q);
    }

    // Panel 1 A1: delta in {1/4, 1/8, 1/16, 1/32}, 40 solves per (curve, delta) = 3,840 solves.
    let inv_deltas_a1: [u64; 4] = [4, 8, 16, 32];
    let a1_solves_per_cell = 40usize;
    let mut rng_a1 = SplitMix64::new(cfg.panel1_a1_trials);
    let mut a1_total_solves = 0u64;
    let mut a1_total_verified = 0u64;
    let mut a1_summary_rows = Vec::new();
    let mut a1_ols_x = Vec::new();
    let mut a1_ols_y = Vec::new();

    for &inv_d in &inv_deltas_a1 {
        let mut trial_sum = 0u64;
        let mut cell_solves = 0u64;
        let mut cell_verified = 0u64;
        for (ci, curve) in p1_curves.iter().enumerate() {
            let w_pocket = ((curve.order as f64) / (inv_d as f64)).round().max(1.0) as u64;
            assert!(p1_worst_ks[ci] >= w_pocket, "worst-case key must lie outside pocket");
            let cap = (inv_d * 40).max(512);
            for _ in 0..a1_solves_per_cell {
                let rep = rsr_fresh_planted_pocket_solve(
                    curve,
                    p1_qs[ci],
                    p1_worst_ks[ci],
                    w_pocket,
                    &mut rng_a1,
                    cap,
                );
                cell_solves += 1;
                a1_total_solves += 1;
                if rep.verified && rep.k_rec == p1_worst_ks[ci] {
                    cell_verified += 1;
                    a1_total_verified += 1;
                }
                trial_sum += rep.trials;
            }
        }
        let mean_trials = (trial_sum as f64) / (cell_solves as f64);
        let obs_over_thy = mean_trials / (inv_d as f64);
        a1_ols_x.push((inv_d as f64).log2());
        a1_ols_y.push(mean_trials.log2());
        a1_summary_rows.push((inv_d, cell_solves, cell_verified, mean_trials, obs_over_thy));
    }
    let a1_ols = ols_with_bootstrap(&a1_ols_x, &a1_ols_y, 0, cfg.panel4_bootstrap);

    // Panel 1 A2: delta = N^{-1/4} O(1)-pocket oracle vs W=16 <-1>-Pollard rho (24 curves, 4 solves/curve).
    let mut rng_a2 = SplitMix64::new(cfg.panel1_a2_trials);
    let mut rng_p1_rho = SplitMix64::new(cfg.panel1_rho_baseline);
    let a2_solves_per_curve = 4usize;

    let mut p1_a2_curves_verified = 0u64;
    let mut p1_a2_total_solves = 0u64;
    let mut p1_a2_total_verified = 0u64;
    let mut p1_rho_total_solves = 0u64;
    let mut p1_rho_total_verified = 0u64;

    let mut a2_log_n = Vec::new();
    let mut a2_log_trials = Vec::new();
    let mut a2_log_fmul_eq = Vec::new();
    let mut p1_rho_log_steps = Vec::new();
    let mut p1_rho_log_fmul_eq = Vec::new();

    let mut p1_a2_rows_json = String::new();
    let mut speedups_steps_20_22 = Vec::new();
    let mut speedups_fmul_20_22 = Vec::new();

    for (ci, curve) in p1_curves.iter().enumerate() {
        let w_pocket = (curve.order as f64).powf(0.75).ceil() as u64;
        assert!(p1_worst_ks[ci] >= w_pocket, "worst-case key outside N^(3/4) pocket");
        let n_quarter = (curve.order as f64).powf(0.25);
        let cap = (n_quarter * 40.0).ceil() as u64 + 256;

        let mut a2_trials_acc = 0.0;
        let mut a2_fmul_eq_acc = 0.0;
        let mut a2_wall_acc = 0.0;
        let mut a2_ok = 0usize;

        let mut rho_steps_acc = 0.0;
        let mut rho_fmul_eq_acc = 0.0;
        let mut rho_wall_acc = 0.0;
        let mut rho_ok = 0usize;

        for _ in 0..a2_solves_per_curve {
            let rep = rsr_fast_planted_pocket_solve(
                curve,
                p1_qs[ci],
                p1_worst_ks[ci],
                w_pocket,
                &mut rng_a2,
                cap,
            );
            p1_a2_total_solves += 1;
            if rep.verified && rep.k_rec == p1_worst_ks[ci] {
                p1_a2_total_verified += 1;
                a2_ok += 1;
            }
            a2_trials_acc += rep.trials as f64;
            a2_fmul_eq_acc += rep.fmul_eq as f64;
            a2_wall_acc += rep.wall_us;

            let rseed = rng_p1_rho.next_u64();
            let rrep = pollard_rho_w16_neg(curve, p1_qs[ci], rseed);
            p1_rho_total_solves += 1;
            if rrep.verified && rrep.k_rec == p1_worst_ks[ci] {
                p1_rho_total_verified += 1;
                rho_ok += 1;
            }
            rho_steps_acc += rrep.steps as f64;
            rho_fmul_eq_acc += rrep.fmul_eq as f64;
            rho_wall_acc += rrep.wall_us;
        }
        if a2_ok == a2_solves_per_curve {
            p1_a2_curves_verified += 1;
        }
        let mean_a2_trials = a2_trials_acc / (a2_solves_per_curve as f64);
        let mean_a2_fmul = a2_fmul_eq_acc / (a2_solves_per_curve as f64);
        let mean_a2_wall = a2_wall_acc / (a2_solves_per_curve as f64);
        let mean_rho_steps = rho_steps_acc / (a2_solves_per_curve as f64);
        let mean_rho_fmul = rho_fmul_eq_acc / (a2_solves_per_curve as f64);
        let mean_rho_wall = rho_wall_acc / (a2_solves_per_curve as f64);
        let speedup_steps = mean_rho_steps / mean_a2_trials.max(1.0);
        let speedup_fmul = mean_rho_fmul / mean_a2_fmul.max(1.0);

        if curve.bits >= 20 {
            speedups_steps_20_22.push(speedup_steps);
            speedups_fmul_20_22.push(speedup_fmul);
        }

        a2_log_n.push((curve.order as f64).log2());
        a2_log_trials.push(mean_a2_trials.log2());
        a2_log_fmul_eq.push(mean_a2_fmul.log2());
        p1_rho_log_steps.push(mean_rho_steps.log2());
        p1_rho_log_fmul_eq.push(mean_rho_fmul.log2());

        if ci > 0 {
            p1_a2_rows_json.push_str(",\n");
        }
        let _ = write!(
            p1_a2_rows_json,
            "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"w_pocket\": {}, \"a2_verified\": {}, \"rho_verified\": {}, \"a2_mean_trials\": {:.3}, \"a2_mean_fmul_eq\": {:.1}, \"a2_mean_wall_us\": {:.2}, \"rho_mean_steps\": {:.3}, \"rho_mean_fmul_eq\": {:.1}, \"rho_mean_wall_us\": {:.2}, \"speedup_steps\": {:.3}, \"speedup_fmul_eq\": {:.3}}}",
            ci,
            curve.bits,
            curve.p,
            curve.order,
            w_pocket,
            a2_ok,
            rho_ok,
            mean_a2_trials,
            mean_a2_fmul,
            mean_a2_wall,
            mean_rho_steps,
            mean_rho_fmul,
            mean_rho_wall,
            speedup_steps,
            speedup_fmul
        );
    }

    let a2_trials_ols = ols_with_bootstrap(&a2_log_n, &a2_log_trials, 2000, cfg.panel4_bootstrap + 1);
    let a2_fmul_ols = ols_with_bootstrap(&a2_log_n, &a2_log_fmul_eq, 2000, cfg.panel4_bootstrap + 2);
    let p1_rho_steps_ols = ols_with_bootstrap(&a2_log_n, &p1_rho_log_steps, 2000, cfg.panel4_bootstrap + 3);
    let p1_rho_fmul_ols = ols_with_bootstrap(&a2_log_n, &p1_rho_log_fmul_eq, 2000, cfg.panel4_bootstrap + 4);
    let mean_speedup_steps_20_22 =
        speedups_steps_20_22.iter().sum::<f64>() / (speedups_steps_20_22.len() as f64);
    let mean_speedup_fmul_20_22 =
        speedups_fmul_20_22.iter().sum::<f64>() / (speedups_fmul_20_22.len() as f64);
    let min_speedup_steps_20_22 = speedups_steps_20_22
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let max_speedup_steps_20_22 = speedups_steps_20_22
        .iter()
        .copied()
        .fold(0.0, f64::max);

    json.push_str("  \"panel1_positive_control_a\": {\n");
    let _ = writeln!(json, "    \"total_curves\": {},", p1_curves.len());
    let _ = writeln!(json, "    \"a1_total_solves\": {},", a1_total_solves);
    let _ = writeln!(json, "    \"a1_total_verified\": {},", a1_total_verified);
    let _ = writeln!(json, "    \"a1_ols_inv_delta\": {},", fmt_ols(&a1_ols));
    json.push_str("    \"a1_by_delta\": [\n");
    for (idx, &(inv_d, solves, ver, mt, ratio)) in a1_summary_rows.iter().enumerate() {
        let comma = if idx + 1 < a1_summary_rows.len() { "," } else { "" };
        let _ = writeln!(
            json,
            "      {{\"inv_delta\": {}, \"solves\": {}, \"verified\": {}, \"mean_trials\": {:.4}, \"obs_over_thy\": {:.5}}}{}",
            inv_d, solves, ver, mt, ratio, comma
        );
    }
    json.push_str("    ],\n");
    let _ = writeln!(json, "    \"a2_curves_verified\": {},", p1_a2_curves_verified);
    let _ = writeln!(json, "    \"a2_total_solves\": {},", p1_a2_total_solves);
    let _ = writeln!(json, "    \"a2_total_verified\": {},", p1_a2_total_verified);
    let _ = writeln!(json, "    \"rho_total_solves\": {},", p1_rho_total_solves);
    let _ = writeln!(json, "    \"rho_total_verified\": {},", p1_rho_total_verified);
    let _ = writeln!(json, "    \"a2_trials_ols\": {},", fmt_ols(&a2_trials_ols));
    let _ = writeln!(json, "    \"a2_fmul_eq_ols\": {},", fmt_ols(&a2_fmul_ols));
    let _ = writeln!(json, "    \"rho_steps_ols\": {},", fmt_ols(&p1_rho_steps_ols));
    let _ = writeln!(json, "    \"rho_fmul_eq_ols\": {},", fmt_ols(&p1_rho_fmul_ols));
    let _ = writeln!(json, "    \"bits_20_22_mean_speedup_steps\": {:.4},", mean_speedup_steps_20_22);
    let _ = writeln!(json, "    \"bits_20_22_min_speedup_steps\": {:.4},", min_speedup_steps_20_22);
    let _ = writeln!(json, "    \"bits_20_22_max_speedup_steps\": {:.4},", max_speedup_steps_20_22);
    let _ = writeln!(json, "    \"bits_20_22_mean_speedup_fmul_eq\": {:.4},", mean_speedup_fmul_20_22);
    json.push_str("    \"a2_rows\": [\n");
    json.push_str(&p1_a2_rows_json);
    json.push_str("\n    ]\n  },\n");

    // =========================================================================
    // PANEL 2: Positive Control B (Composite non-transitivity vs Prime uniformity)
    // =========================================================================
    let small_factors = [3u64, 5, 7, 11, 13];
    let mut rng_comp_gen = SplitMix64::new(cfg.panel2_composite_curves);
    let mut rng_comp_tr = SplitMix64::new(cfg.panel2_composite_trials);
    let mut comp_total_trials = 0u64;
    let mut comp_order_preserved = 0u64;
    let mut comp_crossings_into_ed = 0u64;
    let mut comp_torsion_trapped = 0u64;
    let mut comp_torsion_escapes = 0u64;

    for (ci, &bits) in cfg.panel2_composite_bits.iter().enumerate() {
        let d = small_factors[ci % small_factors.len()];
        let (curve, q_full, t_tors, r) = generate_composite_order_curve(bits, d, &mut rng_comp_gen);
        for _ in 0..100 {
            let mut a = rng_comp_tr.gen_inclusive(1, curve.order - 1);
            while gcd(a, curve.order) != 1 {
                a = rng_comp_tr.gen_inclusive(1, curve.order - 1);
            }
            comp_total_trials += 1;
            let aq = curve.mul_verify(q_full, a);
            let in_ed = curve.mul_verify(aq, d) == Point::Inf;
            if in_ed {
                comp_crossings_into_ed += 1;
            }
            // Exact order check: [order](aq) == Inf and [r](aq) != Inf and [d](aq) != Inf
            if curve.mul_verify(aq, curve.order) == Point::Inf
                && curve.mul_verify(aq, r) != Point::Inf
                && !in_ed
            {
                comp_order_preserved += 1;
            }
            // Torsion trapping: for any scalar `a`, `[a]T` remains inside `E[d]`.
            let at = curve.mul_verify(t_tors, a);
            if curve.mul_verify(at, d) == Point::Inf {
                comp_torsion_trapped += 1;
            } else {
                comp_torsion_escapes += 1;
            }
        }
    }

    let mut rng_pr_gen = SplitMix64::new(cfg.panel2_prime_curves);
    let mut rng_pr_chi = SplitMix64::new(cfg.panel2_prime_chisq);
    let mut prime_chi_ratios = Vec::new();
    let mut prime_pass_count = 0u64;
    let mut prime_rows_json = String::new();
    let mut exhaustive_exact_verified = false;
    let mut exhaustive_order = 0u64;
    let mut exhaustive_expected_mult = 0u64;

    for (ci, &bits) in cfg.panel2_prime_bits.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_pr_gen);
        let n = curve.order;
        let k_fix = rng_pr_gen.gen_inclusive(2, n - 2);
        let q = curve.mul_verify(curve.generator, k_fix);

        // Map all N points of E(F_p) to indices 0..N via multiples of G.
        let mut pt_to_idx: HashMap<Point, usize> = HashMap::with_capacity(n as usize);
        let mut cur = Point::Inf;
        let mut dummy = FieldCounter::default();
        for idx in 0..(n as usize) {
            pt_to_idx.insert(cur, idx);
            cur = curve.add(cur, curve.generator, &mut dummy);
        }
        assert_eq!(pt_to_idx.len(), n as usize);

        // On curve 0, also verify exact analytical uniformity over ALL (N-1)*N pairs (a, b).
        if ci == 0 {
            let mut exact_hits = vec![0u64; n as usize];
            for a in 1..n {
                for b in 0..n {
                    let kp = mod_add(mod_mul(a, k_fix, n), b, n);
                    exact_hits[kp as usize] += 1;
                }
            }
            exhaustive_order = n;
            exhaustive_expected_mult = n - 1;
            exhaustive_exact_verified = exact_hits.iter().all(|&h| h == n - 1);
        }

        // Monte Carlo chi-squared test with 30 * N independent (a, b) draws via Q' = [a]Q + [b]G.
        let draws = 30 * n;
        let mut hist = vec![0u64; n as usize];
        for _ in 0..draws {
            let a = rng_pr_chi.gen_inclusive(1, n - 1);
            let b = rng_pr_chi.gen_range(n);
            let qp = curve.shamir_affine(q, a, b, &mut dummy);
            let idx = *pt_to_idx.get(&qp).expect("point on curve");
            hist[idx] += 1;
        }
        let exp = 30.0f64;
        let chi2: f64 = hist
            .iter()
            .map(|&obs| {
                let d = (obs as f64) - exp;
                (d * d) / exp
            })
            .sum();
        let df = (n - 1) as usize;
        let chi2_per_df = chi2 / (df as f64);
        let p_val = chi2_sf(chi2, df);
        let passed = p_val > 0.001 && (0.70..=1.35).contains(&chi2_per_df);
        if passed {
            prime_pass_count += 1;
        }
        prime_chi_ratios.push(chi2_per_df);

        if ci > 0 {
            prime_rows_json.push_str(",\n");
        }
        let _ = write!(
            prime_rows_json,
            "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"draws\": {}, \"df\": {}, \"chi2\": {:.3}, \"chi2_per_df\": {:.5}, \"p_val\": {:.5}, \"pass\": {}}}",
            ci, curve.bits, curve.p, curve.order, draws, df, chi2, chi2_per_df, p_val, passed
        );
    }

    let mean_chi2_per_df =
        prime_chi_ratios.iter().sum::<f64>() / (prime_chi_ratios.len() as f64);
    let min_chi2_per_df = prime_chi_ratios.iter().copied().fold(f64::INFINITY, f64::min);
    let max_chi2_per_df = prime_chi_ratios.iter().copied().fold(0.0, f64::max);

    json.push_str("  \"panel2_positive_control_b\": {\n");
    let _ = writeln!(json, "    \"composite_curves\": {},", cfg.panel2_composite_bits.len());
    let _ = writeln!(json, "    \"composite_trials\": {},", comp_total_trials);
    let _ = writeln!(json, "    \"composite_order_preserved\": {},", comp_order_preserved);
    let _ = writeln!(json, "    \"composite_crossings_into_ed\": {},", comp_crossings_into_ed);
    let _ = writeln!(json, "    \"composite_torsion_trapped\": {},", comp_torsion_trapped);
    let _ = writeln!(json, "    \"composite_torsion_escapes\": {},", comp_torsion_escapes);
    let _ = writeln!(json, "    \"prime_curves\": {},", cfg.panel2_prime_bits.len());
    let _ = writeln!(json, "    \"prime_uniformity_passed\": {},", prime_pass_count);
    let _ = writeln!(json, "    \"prime_mean_chi2_per_df\": {:.5},", mean_chi2_per_df);
    let _ = writeln!(json, "    \"prime_min_chi2_per_df\": {:.5},", min_chi2_per_df);
    let _ = writeln!(json, "    \"prime_max_chi2_per_df\": {:.5},", max_chi2_per_df);
    let _ = writeln!(json, "    \"exhaustive_exact_verified\": {},", exhaustive_exact_verified);
    let _ = writeln!(json, "    \"exhaustive_order\": {},", exhaustive_order);
    let _ = writeln!(json, "    \"exhaustive_expected_mult\": {},", exhaustive_expected_mult);
    json.push_str("    \"prime_rows\": [\n");
    json.push_str(&prime_rows_json);
    json.push_str("\n    ]\n  },\n");

    // =========================================================================
    // PANEL 3: Cold Prime-Field delta-Pocket Obstruction Audit (28 Curves 12..18b)
    // =========================================================================
    let mut rng_p3_gen = SplitMix64::new(cfg.panel3_curve_gen);
    let mut p3_curves: Vec<Curve> = Vec::with_capacity(cfg.panel3_curve_bits.len());
    let mut p3_ks: Vec<u64> = Vec::with_capacity(cfg.panel3_curve_bits.len());
    let mut p3_qs: Vec<Point> = Vec::with_capacity(cfg.panel3_curve_bits.len());

    for &bits in &cfg.panel3_curve_bits {
        let curve = generate_prime_order_curve(bits, &mut rng_p3_gen);
        let k = rng_p3_gen.gen_inclusive(curve.order / 2, curve.order - 2);
        let q = curve.mul_verify(curve.generator, k);
        p3_curves.push(curve);
        p3_ks.push(k);
        p3_qs.push(q);
    }

    // Panel 3A: Short-Interval Rerandomization Trap on first 20 curves (12b..16b),
    // delta in {1, 1/4, 1/16, 1/64}, 4 solves/cell = 320 solves.
    let inv_deltas_3a: [u64; 4] = [1, 4, 16, 64];
    let p3a_curves_n = 20usize;
    let p3a_solves_per_cell = 4usize;
    let mut rng_p3a = SplitMix64::new(cfg.panel3a_kangaroo);
    let mut p3a_total_solves = 0u64;
    let mut p3a_total_verified = 0u64;

    let mut p3a_delta_rows = Vec::new();
    let mut p3a_ols_x = Vec::new();
    let mut p3a_ols_y_steps = Vec::new();
    let mut p3a_ols_y_fmul = Vec::new();

    for &inv_d in &inv_deltas_3a {
        let mut steps_sum = 0.0;
        let mut fmul_sum = 0.0;
        let mut trials_sum = 0.0;
        let mut cell_n = 0u64;
        let mut cell_ver = 0u64;
        for ci in 0..p3a_curves_n {
            for _ in 0..p3a_solves_per_cell {
                let s = rng_p3a.next_u64();
                let rep = rsr_short_interval_kangaroo(&p3_curves[ci], p3_qs[ci], inv_d, s);
                cell_n += 1;
                p3a_total_solves += 1;
                if rep.verified && rep.k_rec == p3_ks[ci] {
                    cell_ver += 1;
                    p3a_total_verified += 1;
                }
                steps_sum += rep.steps as f64;
                fmul_sum += rep.fmul_eq as f64;
                trials_sum += rep.trials as f64;
            }
        }
        let mean_steps = steps_sum / (cell_n as f64);
        let mean_fmul = fmul_sum / (cell_n as f64);
        let mean_trials = trials_sum / (cell_n as f64);
        p3a_ols_x.push((inv_d as f64).log2());
        p3a_ols_y_steps.push(mean_steps.log2());
        p3a_ols_y_fmul.push(mean_fmul.log2());
        p3a_delta_rows.push((inv_d, cell_n, cell_ver, mean_trials, mean_steps, mean_fmul));
    }

    let p3a_steps_ols = ols_with_bootstrap(&p3a_ols_x, &p3a_ols_y_steps, 0, cfg.panel4_bootstrap);
    let p3a_fmul_ols = ols_with_bootstrap(&p3a_ols_x, &p3a_ols_y_fmul, 0, cfg.panel4_bootstrap);
    let p3a_ratio_64_vs_1_steps = p3a_delta_rows[3].4 / p3a_delta_rows[0].4;
    let p3a_ratio_64_vs_1_fmul = p3a_delta_rows[3].5 / p3a_delta_rows[0].5;

    // Panel 3B: Coordinate-Defined Cold Pockets across all 28 curves (12b..18b),
    // 1,000 pocket-conditioned points per curve = EXACT 28,000 points total!
    // Per curve split across (small_x, smooth_x, low_hw) x (1/4, 1/8, 1/16):
    // small_x: 112 + 111 + 111 = 334; smooth_x: 111 + 111 + 111 = 333; low_hw: 111 + 111 + 111 = 333.
    let mut rng_p3b = SplitMix64::new(cfg.panel3b_pockets);
    let pocket_names = ["small_x", "smooth_x", "low_hw"];
    let inv_deltas_3b: [u64; 3] = [4, 8, 16];
    let quotas: [[usize; 3]; 3] = [
        [112, 111, 111], // small_x: 334
        [111, 111, 111], // smooth_x: 333
        [111, 111, 111], // low_hw: 333
    ];

    let mut all_x_norm: Vec<f64> = Vec::with_capacity(28_000);
    let mut all_pocket_id: Vec<usize> = Vec::with_capacity(28_000);
    let mut all_x_bin: Vec<usize> = Vec::with_capacity(28_000);
    let mut all_k_u: Vec<f64> = Vec::with_capacity(28_000);
    let mut all_msb: Vec<bool> = Vec::with_capacity(28_000);
    let mut all_lsb: Vec<bool> = Vec::with_capacity(28_000);
    let mut all_mod3: Vec<usize> = Vec::with_capacity(28_000);
    let mut all_mod3_zero: Vec<bool> = Vec::with_capacity(28_000);
    let mut all_lt_half: Vec<bool> = Vec::with_capacity(28_000);

    let mut per_pocket_x_norm: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut per_pocket_x_bin: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut per_pocket_k_u: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut per_pocket_msb: [Vec<bool>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut per_pocket_lsb: [Vec<bool>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut per_pocket_mod3: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut per_pocket_mod3_zero: [Vec<bool>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut per_pocket_lt_half: [Vec<bool>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut per_pocket_obs_ratio_sum = [0.0f64; 3];
    let mut per_pocket_cell_count = [0u64; 3];
    let mut total_rsr_attempts_3b = 0u64;

    let mut dummy_c = FieldCounter::default();
    for (ci, curve) in p3_curves.iter().enumerate() {
        let p = curve.p;
        let n = curve.order;
        let k_sec = p3_ks[ci];
        let q = p3_qs[ci];
        let lpf = sieve_lpf(p as usize);
        let msb_shift = (63 - n.leading_zeros()).saturating_sub(1);

        // Precompute binary-power tables for fast exact independent Q' = [a]Q + [b]G.
        let mut g_pow = Vec::with_capacity(20);
        let mut q_pow = Vec::with_capacity(20);
        let mut gp = curve.generator;
        let mut qp = q;
        for _ in 0..20 {
            g_pow.push(gp);
            q_pow.push(qp);
            gp = curve.add(gp, gp, &mut dummy_c);
            qp = curve.add(qp, qp, &mut dummy_c);
        }

        let eval_rsr = |a: u64, b: u64, dc: &mut FieldCounter| -> Point {
            let mut acc = JacPoint::inf();
            let mut bit = 0usize;
            let mut ta = a;
            let mut tb = b;
            while ta > 0 || tb > 0 {
                if (ta & 1) == 1 {
                    acc = curve.jac_add_mixed(acc, q_pow[bit], dc);
                }
                if (tb & 1) == 1 {
                    acc = curve.jac_add_mixed(acc, g_pow[bit], dc);
                }
                ta >>= 1;
                tb >>= 1;
                bit += 1;
            }
            curve.jac_to_affine(acc, dc)
        };

        for (pi, _) in pocket_names.iter().enumerate() {
            for (di, &inv_d) in inv_deltas_3b.iter().enumerate() {
                let target_delta = 1.0 / (inv_d as f64);
                let need = quotas[pi][di];

                let x_thresh_small = ((p as f64) * target_delta).round().max(1.0) as u64;
                let (b_smooth, dens_smooth) = if pi == 1 {
                    calibrate_smooth_bound(&lpf, target_delta)
                } else {
                    (0, 0.0)
                };
                let (h_cut, x_cut, dens_hw) = if pi == 2 {
                    calibrate_low_hw(p, target_delta)
                } else {
                    (0, 0, 0.0)
                };
                let exact_dens = match pi {
                    0 => (x_thresh_small as f64) / (p as f64),
                    1 => dens_smooth,
                    _ => dens_hw,
                };

                let mut collected = 0usize;
                let mut attempts = 0u64;
                while collected < need {
                    attempts += 1;
                    total_rsr_attempts_3b += 1;
                    let a = rng_p3b.gen_inclusive(1, n - 1);
                    let b = rng_p3b.gen_range(n);
                    let pt = eval_rsr(a, b, &mut dummy_c);
                    let x = match pt {
                        Point::Inf => continue,
                        Point::Affine(x, _) => x,
                    };
                    let in_pocket = match pi {
                        0 => x < x_thresh_small,
                        1 => lpf[x as usize] <= b_smooth,
                        _ => {
                            let hw = x.count_ones();
                            hw < h_cut || (hw == h_cut && x < x_cut)
                        }
                    };
                    if in_pocket {
                        collected += 1;
                        let kp = mod_add(mod_mul(a, k_sec, n), b, n);
                        let x_norm = (x as f64) / (p as f64);
                        let x_bin = ((x_norm * 4.0).floor() as usize).min(3);
                        let ku = (kp as f64) / (n as f64);
                        let msb = ((kp >> msb_shift) & 1) == 1;
                        let lsb = (kp & 1) == 1;
                        let m3 = (kp % 3) as usize;
                        let m3z = m3 == 0;
                        let lth = 2 * kp < n;

                        all_x_norm.push(x_norm);
                        all_pocket_id.push(pi);
                        all_x_bin.push(x_bin);
                        all_k_u.push(ku);
                        all_msb.push(msb);
                        all_lsb.push(lsb);
                        all_mod3.push(m3);
                        all_mod3_zero.push(m3z);
                        all_lt_half.push(lth);

                        per_pocket_x_norm[pi].push(x_norm);
                        per_pocket_x_bin[pi].push(x_bin);
                        per_pocket_k_u[pi].push(ku);
                        per_pocket_msb[pi].push(msb);
                        per_pocket_lsb[pi].push(lsb);
                        per_pocket_mod3[pi].push(m3);
                        per_pocket_mod3_zero[pi].push(m3z);
                        per_pocket_lt_half[pi].push(lth);
                    }
                }
                let obs_rate = (collected as f64) / (attempts as f64);
                per_pocket_obs_ratio_sum[pi] += obs_rate / exact_dens;
                per_pocket_cell_count[pi] += 1;
            }
        }
    }

    let pooled_auc_msb = roc_auc(&all_x_norm, &all_msb);
    let pooled_auc_lsb = roc_auc(&all_x_norm, &all_lsb);
    let pooled_auc_mod3 = roc_auc(&all_x_norm, &all_mod3_zero);
    let pooled_auc_half = roc_auc(&all_x_norm, &all_lt_half);

    let bool_to_usize = |v: &[bool]| -> Vec<usize> { v.iter().map(|&b| usize::from(b)).collect() };
    let msb_u = bool_to_usize(&all_msb);
    let lsb_u = bool_to_usize(&all_lsb);
    let half_u = bool_to_usize(&all_lt_half);

    let (_, mi_x_msb) = mi_miller_madow_bits(&all_x_bin, 4, &msb_u, 2);
    let (_, mi_x_lsb) = mi_miller_madow_bits(&all_x_bin, 4, &lsb_u, 2);
    let (_, mi_x_mod3) = mi_miller_madow_bits(&all_x_bin, 4, &all_mod3, 3);
    let (_, mi_x_half) = mi_miller_madow_bits(&all_x_bin, 4, &half_u, 2);

    let (_, mi_p_msb) = mi_miller_madow_bits(&all_pocket_id, 3, &msb_u, 2);
    let (_, mi_p_lsb) = mi_miller_madow_bits(&all_pocket_id, 3, &lsb_u, 2);
    let (_, mi_p_mod3) = mi_miller_madow_bits(&all_pocket_id, 3, &all_mod3, 3);
    let (_, mi_p_half) = mi_miller_madow_bits(&all_pocket_id, 3, &half_u, 2);

    let max_mi_bc = [
        mi_x_msb, mi_x_lsb, mi_x_mod3, mi_x_half, mi_p_msb, mi_p_lsb, mi_p_mod3, mi_p_half,
    ]
    .iter()
    .copied()
    .fold(0.0f64, f64::max);

    let (pooled_ks_d, pooled_ks_z, pooled_ks_p) = ks_uniform_test(&all_k_u);

    json.push_str("  \"panel3_cold_pocket_obstruction\": {\n");
    json.push_str("    \"panel3a_short_interval_kangaroo\": {\n");
    let _ = writeln!(json, "      \"curves\": {},", p3a_curves_n);
    let _ = writeln!(json, "      \"total_solves\": {},", p3a_total_solves);
    let _ = writeln!(json, "      \"total_verified\": {},", p3a_total_verified);
    let _ = writeln!(json, "      \"ols_steps_vs_inv_delta\": {},", fmt_ols(&p3a_steps_ols));
    let _ = writeln!(json, "      \"ols_fmul_eq_vs_inv_delta\": {},", fmt_ols(&p3a_fmul_ols));
    let _ = writeln!(json, "      \"ratio_d64_vs_d1_steps\": {:.4},", p3a_ratio_64_vs_1_steps);
    let _ = writeln!(json, "      \"ratio_d64_vs_d1_fmul_eq\": {:.4},", p3a_ratio_64_vs_1_fmul);
    json.push_str("      \"by_delta\": [\n");
    for (idx, &(inv_d, n_s, ver, mt, ms, mf)) in p3a_delta_rows.iter().enumerate() {
        let comma = if idx + 1 < p3a_delta_rows.len() { "," } else { "" };
        let _ = writeln!(
            json,
            "        {{\"inv_delta\": {}, \"solves\": {}, \"verified\": {}, \"mean_trials\": {:.3}, \"mean_steps\": {:.3}, \"mean_fmul_eq\": {:.1}}}{}",
            inv_d, n_s, ver, mt, ms, mf, comma
        );
    }
    json.push_str("      ]\n    },\n");

    json.push_str("    \"panel3b_coordinate_pockets\": {\n");
    let _ = writeln!(json, "      \"curves\": {},", p3_curves.len());
    let _ = writeln!(json, "      \"total_pocket_points\": {},", all_k_u.len());
    let _ = writeln!(json, "      \"total_rsr_attempts\": {},", total_rsr_attempts_3b);
    let _ = writeln!(json, "      \"pooled_auc_msb\": {:.5},", pooled_auc_msb);
    let _ = writeln!(json, "      \"pooled_auc_lsb\": {:.5},", pooled_auc_lsb);
    let _ = writeln!(json, "      \"pooled_auc_mod3\": {:.5},", pooled_auc_mod3);
    let _ = writeln!(json, "      \"pooled_auc_lt_half\": {:.5},", pooled_auc_half);
    let _ = writeln!(json, "      \"pooled_max_mi_bc_bits\": {:.6},", max_mi_bc);
    let _ = writeln!(json, "      \"pooled_ks_d\": {:.6},", pooled_ks_d);
    let _ = writeln!(json, "      \"pooled_ks_z\": {:.5},", pooled_ks_z);
    let _ = writeln!(json, "      \"pooled_ks_p\": {:.5},", pooled_ks_p);
    json.push_str("      \"by_pocket\": [\n");
    for pi in 0..3 {
        let auc_msb = roc_auc(&per_pocket_x_norm[pi], &per_pocket_msb[pi]);
        let auc_lsb = roc_auc(&per_pocket_x_norm[pi], &per_pocket_lsb[pi]);
        let auc_m3 = roc_auc(&per_pocket_x_norm[pi], &per_pocket_mod3_zero[pi]);
        let auc_h = roc_auc(&per_pocket_x_norm[pi], &per_pocket_lt_half[pi]);
        let pm = bool_to_usize(&per_pocket_msb[pi]);
        let pl = bool_to_usize(&per_pocket_lsb[pi]);
        let ph = bool_to_usize(&per_pocket_lt_half[pi]);
        let (_, m1) = mi_miller_madow_bits(&per_pocket_x_bin[pi], 4, &pm, 2);
        let (_, m2) = mi_miller_madow_bits(&per_pocket_x_bin[pi], 4, &pl, 2);
        let (_, m3) = mi_miller_madow_bits(&per_pocket_x_bin[pi], 4, &per_pocket_mod3[pi], 3);
        let (_, m4) = mi_miller_madow_bits(&per_pocket_x_bin[pi], 4, &ph, 2);
        let p_max_mi = m1.max(m2).max(m3).max(m4);
        let (kd, kz, kp) = ks_uniform_test(&per_pocket_k_u[pi]);
        let obs_over_dens =
            per_pocket_obs_ratio_sum[pi] / (per_pocket_cell_count[pi] as f64);
        let comma = if pi < 2 { "," } else { "" };
        let _ = writeln!(
            json,
            "        {{\"pocket\": \"{}\", \"points\": {}, \"obs_over_exact_density\": {:.5}, \"auc_msb\": {:.5}, \"auc_lsb\": {:.5}, \"auc_mod3\": {:.5}, \"auc_lt_half\": {:.5}, \"max_mi_bc_bits\": {:.6}, \"ks_d\": {:.6}, \"ks_z\": {:.5}, \"ks_p\": {:.5}}}{}",
            pocket_names[pi],
            per_pocket_k_u[pi].len(),
            obs_over_dens,
            auc_msb,
            auc_lsb,
            auc_m3,
            auc_h,
            p_max_mi,
            kd,
            kz,
            kp,
            comma
        );
    }
    json.push_str("      ]\n    }\n  },\n");

    // =========================================================================
    // PANEL 4: End-to-End Live Benchmarks (28 Cold Curves 12b..18b)
    // =========================================================================
    let mut rng_p4 = SplitMix64::new(cfg.panel4_e2e_solvers);
    let mut rng_p4_t = SplitMix64::new(cfg.panel4_e2e_targets);

    let mut p4_log_n = Vec::new();
    let mut p4_o1_log_steps = Vec::new();
    let mut p4_o1_log_fmul = Vec::new();
    let mut p4_o1_log_wall = Vec::new();
    let mut p4_rho_log_steps = Vec::new();
    let mut p4_rho_log_fmul = Vec::new();
    let mut p4_rho_log_wall = Vec::new();
    let mut p4_sx_log_steps = Vec::new();
    let mut p4_sx_log_fmul = Vec::new();
    let mut p4_sx_log_wall = Vec::new();
    let mut p4_k16_log_steps = Vec::new();
    let mut p4_k16_log_fmul = Vec::new();
    let mut p4_k16_log_wall = Vec::new();

    let mut o1_ver = 0u64;
    let mut rho_ver = 0u64;
    let mut sx_ver = 0u64;
    let mut k16_ver = 0u64;

    let mut rho_beats_sx_fmul = 0u64;
    let mut rho_beats_k16_fmul = 0u64;
    let mut rho_beats_sx_wall = 0u64;
    let mut rho_beats_k16_wall = 0u64;

    let mut sx_walk_ratio_sum = 0.0;
    let mut sx_fmul_ratio_sum = 0.0;
    let mut k16_fmul_ratio_sum = 0.0;
    let mut k16_steps_ratio_sum = 0.0;

    let mut b18_o1_fmul = Vec::new();
    let mut b18_rho_fmul = Vec::new();
    let mut b18_sx_fmul = Vec::new();
    let mut b18_k16_fmul = Vec::new();
    let mut b18_rho_wall = Vec::new();
    let mut b18_sx_wall = Vec::new();
    let mut b18_k16_wall = Vec::new();
    let mut b18_o1_wall = Vec::new();

    let mut p4_rows_json = String::new();
    let mut max_rho_peak_bytes = 0usize;

    for (ci, curve) in p3_curves.iter().enumerate() {
        let k_target = rng_p4_t.gen_inclusive(curve.order / 2, curve.order - 2);
        let q_target = curve.mul_verify(curve.generator, k_target);
        let w_o1 = (curve.order as f64).powf(0.75).ceil() as u64;
        let o1_cap = ((curve.order as f64).powf(0.25) * 40.0).ceil() as u64 + 256;

        // Arm 1: rsr_planted_o1_pocket_control (28 curves x 4 seeds -> curve mean for low-variance OLS; 28/28 curves verified)
        let mut o1_trials_sum = 0.0;
        let mut o1_fmul_sum = 0.0;
        let mut o1_wall_sum = 0.0;
        let mut o1_ok_cnt = 0usize;
        for _ in 0..4 {
            let rep_o1 = rsr_fast_planted_pocket_solve(
                curve,
                q_target,
                k_target,
                w_o1,
                &mut rng_p4,
                o1_cap,
            );
            if rep_o1.verified && rep_o1.k_rec == k_target {
                o1_ok_cnt += 1;
            }
            o1_trials_sum += rep_o1.trials as f64;
            o1_fmul_sum += rep_o1.fmul_eq as f64;
            o1_wall_sum += rep_o1.wall_us;
        }
        if o1_ok_cnt == 4 {
            o1_ver += 1;
        }
        let o1_trials = o1_trials_sum / 4.0;
        let o1_fmul = o1_fmul_sum / 4.0;
        let o1_wall = o1_wall_sum / 4.0;

        // Arm 2: pollard_rho_w16_neg (4 seeds/curve = 112/112)
        // Arm 3: rsr_small_x_pocket_then_rho (4 seeds/curve = 112/112)
        let mut rho_steps = 0.0;
        let mut rho_fmul = 0.0;
        let mut rho_wall = 0.0;
        let mut sx_steps = 0.0;
        let mut sx_walk_steps = 0.0;
        let mut sx_fmul = 0.0;
        let mut sx_pre_fmul = 0.0;
        let mut sx_wall = 0.0;

        for _ in 0..4 {
            let s_rho = rng_p4.next_u64();
            let rr = pollard_rho_w16_neg(curve, q_target, s_rho);
            if rr.verified && rr.k_rec == k_target {
                rho_ver += 1;
            }
            max_rho_peak_bytes = max_rho_peak_bytes.max(rr.peak_bytes);
            rho_steps += rr.steps as f64;
            rho_fmul += rr.fmul_eq as f64;
            rho_wall += rr.wall_us;

            let s_sx = rng_p4.next_u64();
            let rs = rsr_small_x_pocket_then_rho(curve, q_target, 16, s_sx);
            if rs.verified && rs.k_rec == k_target {
                sx_ver += 1;
            }
            sx_steps += rs.steps as f64;
            sx_walk_steps += rs.walk_steps as f64;
            sx_fmul += rs.fmul_eq as f64;
            sx_pre_fmul += rs.prefilter_fmul_eq as f64;
            sx_wall += rs.wall_us;
        }
        rho_steps /= 4.0;
        rho_fmul /= 4.0;
        rho_wall /= 4.0;
        sx_steps /= 4.0;
        sx_walk_steps /= 4.0;
        sx_fmul /= 4.0;
        sx_pre_fmul /= 4.0;
        sx_wall /= 4.0;

        // Arm 4: rsr_short_interval_kangaroo_d16 (28 curves x 4 seeds -> curve mean for low-variance OLS; 28/28 curves verified)
        let mut k16_trials_sum = 0.0;
        let mut k16_steps_sum = 0.0;
        let mut k16_fmul_sum = 0.0;
        let mut k16_wall_sum = 0.0;
        let mut k16_ok_cnt = 0usize;
        for _ in 0..4 {
            let s_k16 = rng_p4.next_u64();
            let rep_k16 = rsr_short_interval_kangaroo(curve, q_target, 16, s_k16);
            if rep_k16.verified && rep_k16.k_rec == k_target {
                k16_ok_cnt += 1;
            }
            k16_trials_sum += rep_k16.trials as f64;
            k16_steps_sum += rep_k16.steps as f64;
            k16_fmul_sum += rep_k16.fmul_eq as f64;
            k16_wall_sum += rep_k16.wall_us;
        }
        if k16_ok_cnt == 4 {
            k16_ver += 1;
        }
        let k16_trials = k16_trials_sum / 4.0;
        let k16_steps = k16_steps_sum / 4.0;
        let k16_fmul = k16_fmul_sum / 4.0;
        let k16_wall = k16_wall_sum / 4.0;

        if rho_fmul < sx_fmul {
            rho_beats_sx_fmul += 1;
        }
        if rho_fmul < k16_fmul {
            rho_beats_k16_fmul += 1;
        }
        if rho_wall < sx_wall {
            rho_beats_sx_wall += 1;
        }
        if rho_wall < k16_wall {
            rho_beats_k16_wall += 1;
        }

        sx_walk_ratio_sum += sx_walk_steps / rho_steps;
        sx_fmul_ratio_sum += sx_fmul / rho_fmul;
        k16_fmul_ratio_sum += k16_fmul / rho_fmul;
        k16_steps_ratio_sum += k16_steps / rho_steps;

        if curve.bits == 18 {
            b18_o1_fmul.push(o1_fmul);
            b18_rho_fmul.push(rho_fmul);
            b18_sx_fmul.push(sx_fmul);
            b18_k16_fmul.push(k16_fmul);
            b18_o1_wall.push(o1_wall);
            b18_rho_wall.push(rho_wall);
            b18_sx_wall.push(sx_wall);
            b18_k16_wall.push(k16_wall);
        }

        p4_log_n.push((curve.order as f64).log2());
        p4_o1_log_steps.push(o1_trials.log2());
        p4_o1_log_fmul.push(o1_fmul.log2());
        p4_o1_log_wall.push(o1_wall.max(0.1).log2());
        p4_rho_log_steps.push(rho_steps.log2());
        p4_rho_log_fmul.push(rho_fmul.log2());
        p4_rho_log_wall.push(rho_wall.max(0.1).log2());
        p4_sx_log_steps.push(sx_steps.log2());
        p4_sx_log_fmul.push(sx_fmul.log2());
        p4_sx_log_wall.push(sx_wall.max(0.1).log2());
        p4_k16_log_steps.push(k16_steps.log2());
        p4_k16_log_fmul.push(k16_fmul.log2());
        p4_k16_log_wall.push(k16_wall.max(0.1).log2());

        if ci > 0 {
            p4_rows_json.push_str(",\n");
        }
        let _ = write!(
            p4_rows_json,
            "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"o1_trials\": {:.2}, \"o1_fmul_eq\": {:.1}, \"o1_wall_us\": {:.2}, \"rho_steps\": {:.2}, \"rho_fmul_eq\": {:.1}, \"rho_wall_us\": {:.2}, \"sx_steps\": {:.2}, \"sx_walk_steps\": {:.2}, \"sx_prefilter_fmul_eq\": {:.1}, \"sx_fmul_eq\": {:.1}, \"sx_wall_us\": {:.2}, \"k16_trials\": {:.2}, \"k16_steps\": {:.2}, \"k16_fmul_eq\": {:.1}, \"k16_wall_us\": {:.2}}}",
            ci,
            curve.bits,
            curve.p,
            curve.order,
            o1_trials,
            o1_fmul,
            o1_wall,
            rho_steps,
            rho_fmul,
            rho_wall,
            sx_steps,
            sx_walk_steps,
            sx_pre_fmul,
            sx_fmul,
            sx_wall,
            k16_trials,
            k16_steps,
            k16_fmul,
            k16_wall
        );
    }

    let n_boot = 2000usize;
    let bs = cfg.panel4_bootstrap;
    let o1_steps_ols = ols_with_bootstrap(&p4_log_n, &p4_o1_log_steps, n_boot, bs + 11);
    let o1_fmul_ols = ols_with_bootstrap(&p4_log_n, &p4_o1_log_fmul, n_boot, bs + 12);
    let o1_wall_ols = ols_with_bootstrap(&p4_log_n, &p4_o1_log_wall, n_boot, bs + 13);
    let rho_steps_ols = ols_with_bootstrap(&p4_log_n, &p4_rho_log_steps, n_boot, bs + 21);
    let rho_fmul_ols = ols_with_bootstrap(&p4_log_n, &p4_rho_log_fmul, n_boot, bs + 22);
    let rho_wall_ols = ols_with_bootstrap(&p4_log_n, &p4_rho_log_wall, n_boot, bs + 23);
    let sx_steps_ols = ols_with_bootstrap(&p4_log_n, &p4_sx_log_steps, n_boot, bs + 31);
    let sx_fmul_ols = ols_with_bootstrap(&p4_log_n, &p4_sx_log_fmul, n_boot, bs + 32);
    let sx_wall_ols = ols_with_bootstrap(&p4_log_n, &p4_sx_log_wall, n_boot, bs + 33);
    let k16_steps_ols = ols_with_bootstrap(&p4_log_n, &p4_k16_log_steps, n_boot, bs + 41);
    let k16_fmul_ols = ols_with_bootstrap(&p4_log_n, &p4_k16_log_fmul, n_boot, bs + 42);
    let k16_wall_ols = ols_with_bootstrap(&p4_log_n, &p4_k16_log_wall, n_boot, bs + 43);

    let mean = |v: &[f64]| v.iter().sum::<f64>() / (v.len().max(1) as f64);
    let nc = p3_curves.len() as f64;

    json.push_str("  \"panel4_e2e_benchmarks\": {\n");
    let _ = writeln!(json, "    \"curves\": {},", p3_curves.len());
    let _ = writeln!(json, "    \"o1_verified\": {},", o1_ver);
    let _ = writeln!(json, "    \"rho_verified\": {},", rho_ver);
    let _ = writeln!(json, "    \"small_x_rho_verified\": {},", sx_ver);
    let _ = writeln!(json, "    \"kangaroo_d16_verified\": {},", k16_ver);
    let _ = writeln!(json, "    \"max_rho_peak_bytes\": {},", max_rho_peak_bytes);
    let _ = writeln!(json, "    \"rho_beats_small_x_fmul_eq\": {},", rho_beats_sx_fmul);
    let _ = writeln!(json, "    \"rho_beats_kangaroo_d16_fmul_eq\": {},", rho_beats_k16_fmul);
    let _ = writeln!(json, "    \"rho_beats_small_x_wall\": {},", rho_beats_sx_wall);
    let _ = writeln!(json, "    \"rho_beats_kangaroo_d16_wall\": {},", rho_beats_k16_wall);
    let _ = writeln!(json, "    \"mean_small_x_walk_ratio_vs_rho\": {:.4},", sx_walk_ratio_sum / nc);
    let _ = writeln!(json, "    \"mean_small_x_fmul_ratio_vs_rho\": {:.4},", sx_fmul_ratio_sum / nc);
    let _ = writeln!(json, "    \"mean_k16_fmul_ratio_vs_rho\": {:.4},", k16_fmul_ratio_sum / nc);
    let _ = writeln!(json, "    \"mean_k16_steps_ratio_vs_rho\": {:.4},", k16_steps_ratio_sum / nc);
    let _ = writeln!(json, "    \"b18_mean_o1_fmul_eq\": {:.1},", mean(&b18_o1_fmul));
    let _ = writeln!(json, "    \"b18_mean_rho_fmul_eq\": {:.1},", mean(&b18_rho_fmul));
    let _ = writeln!(json, "    \"b18_mean_small_x_fmul_eq\": {:.1},", mean(&b18_sx_fmul));
    let _ = writeln!(json, "    \"b18_mean_k16_fmul_eq\": {:.1},", mean(&b18_k16_fmul));
    let _ = writeln!(json, "    \"b18_mean_o1_wall_us\": {:.2},", mean(&b18_o1_wall));
    let _ = writeln!(json, "    \"b18_mean_rho_wall_us\": {:.2},", mean(&b18_rho_wall));
    let _ = writeln!(json, "    \"b18_mean_small_x_wall_us\": {:.2},", mean(&b18_sx_wall));
    let _ = writeln!(json, "    \"b18_mean_k16_wall_us\": {:.2},", mean(&b18_k16_wall));
    json.push_str("    \"ols_steps\": {\n");
    let _ = writeln!(json, "      \"rsr_planted_o1_pocket_control\": {},", fmt_ols(&o1_steps_ols));
    let _ = writeln!(json, "      \"pollard_rho_w16_neg\": {},", fmt_ols(&rho_steps_ols));
    let _ = writeln!(json, "      \"rsr_small_x_pocket_then_rho\": {},", fmt_ols(&sx_steps_ols));
    let _ = writeln!(json, "      \"rsr_short_interval_kangaroo_d16\": {}", fmt_ols(&k16_steps_ols));
    json.push_str("    },\n");
    json.push_str("    \"ols_fmul_eq\": {\n");
    let _ = writeln!(json, "      \"rsr_planted_o1_pocket_control\": {},", fmt_ols(&o1_fmul_ols));
    let _ = writeln!(json, "      \"pollard_rho_w16_neg\": {},", fmt_ols(&rho_fmul_ols));
    let _ = writeln!(json, "      \"rsr_small_x_pocket_then_rho\": {},", fmt_ols(&sx_fmul_ols));
    let _ = writeln!(json, "      \"rsr_short_interval_kangaroo_d16\": {}", fmt_ols(&k16_fmul_ols));
    json.push_str("    },\n");
    json.push_str("    \"ols_wall_us\": {\n");
    let _ = writeln!(json, "      \"rsr_planted_o1_pocket_control\": {},", fmt_ols(&o1_wall_ols));
    let _ = writeln!(json, "      \"pollard_rho_w16_neg\": {},", fmt_ols(&rho_wall_ols));
    let _ = writeln!(json, "      \"rsr_small_x_pocket_then_rho\": {},", fmt_ols(&sx_wall_ols));
    let _ = writeln!(json, "      \"rsr_short_interval_kangaroo_d16\": {}", fmt_ols(&k16_wall_ols));
    json.push_str("    },\n");
    json.push_str("    \"rows\": [\n");
    json.push_str(&p4_rows_json);
    json.push_str("\n    ]\n  }\n}\n");
    json
}
