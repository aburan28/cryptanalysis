#![forbid(unsafe_code)]

mod arm1_fq2;
mod arm2_fq3;
mod ec;
mod fp;
mod fq2;
mod fq3;
mod rho;
mod solver_2core;

use arm1_fq2::{run_arm1_cell, select_curve_fq2, solve_weil_descent_fq2};
use arm2_fq3::{run_arm2_cell, select_curve_fq3, solve_ciani_fast_route_fq3};
use fp::FpmCounter;
use std::env;
use std::fs;

const ARM1_PRIMES: [u64; 6] = [31, 61, 101, 151, 251, 331];
const ARM2_PRIMES: [u64; 6] = [11, 17, 23, 31, 41, 47];
const REPLICATES: usize = 3;

const F2_CURVE_SEED: u64 = 0xF2_2026_1222_0001;
const F2_SECRET_SEED: u64 = 0xF2_5EC4_E720_2612;
const F2_RHO_SEED: u64 = 0xF2_4802_0261_2220;

const F3_CURVE_SEED: u64 = 0xF3_2026_1222_0001;
const F3_SECRET_SEED: u64 = 0xF3_5EC4_E720_2612;
const F3_RHO_SEED: u64 = 0xF3_4802_0261_2220;

/// Student-t 97.5th percentile for two-sided 95% CI with `df` degrees of freedom.
fn t_crit_95(df: usize) -> f64 {
    match df {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11 => 2.201,
        12 => 2.179,
        16 => 2.120,
        _ => 1.96,
    }
}

#[derive(Clone, Debug)]
struct OlsFit {
    intercept: f64,
    slope: f64,
    ci_low: f64,
    ci_high: f64,
    r2: f64,
    n: usize,
}

fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (intercept + slope * x);
        sse += resid * resid;
    }
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 {
        ((sse / df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t = t_crit_95(df);
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        intercept,
        slope,
        ci_low: slope - t * se_slope,
        ci_high: slope + t * se_slope,
        r2,
        n,
    }
}

fn median(vals: &mut [u64]) -> u64 {
    vals.sort_unstable();
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        (vals[n / 2 - 1] + vals[n / 2]) / 2
    }
}

fn run_experiment(out_path: Option<&str>) {
    // 1. Planted positive controls (x_secret = 7)
    let mut vc = FpmCounter::new();
    let (c2, _, r2, g2) = select_curve_fq2(31, F2_CURVE_SEED);
    let q2_pt = c2.scalar_mul(g2, 7, &mut vc);
    let p_ctrl2 = solve_weil_descent_fq2(&c2, g2, q2_pt, r2, 0x7777);
    assert!(p_ctrl2.verified && p_ctrl2.x_recovered == 7, "Arm 1 planted control failed");

    let (c3, _, r3, g3) = select_curve_fq3(11, F3_CURVE_SEED);
    let q3_pt = c3.scalar_mul(g3, 7, &mut vc);
    let p_ctrl3 = solve_ciani_fast_route_fq3(&c3, g3, q3_pt, r3, 0x7777);
    assert!(p_ctrl3.verified && p_ctrl3.x_recovered == 7, "Arm 2 planted control failed");

    // 2. Arm 1: F_{q^2}
    let mut arm1_cells = Vec::new();
    for &q in &ARM1_PRIMES {
        for rep in 0..REPLICATES {
            arm1_cells.push(run_arm1_cell(q, rep, F2_CURVE_SEED, F2_SECRET_SEED, F2_RHO_SEED));
        }
    }

    // 3. Arm 2: F_{q^3}
    let mut arm2_cells = Vec::new();
    for &q in &ARM2_PRIMES {
        for rep in 0..REPLICATES {
            arm2_cells.push(run_arm2_cell(q, rep, F3_CURVE_SEED, F3_SECRET_SEED, F3_RHO_SEED));
        }
    }

    // 4. A/A replicate controls (bit-for-bit determinism on identical cell + seed)
    let aa1_a = run_arm1_cell(101, 0, F2_CURVE_SEED, F2_SECRET_SEED, F2_RHO_SEED);
    let aa1_b = run_arm1_cell(101, 0, F2_CURVE_SEED, F2_SECRET_SEED, F2_RHO_SEED);
    let aa1_pass = aa1_a.weil_descent.total_fpm == aa1_b.weil_descent.total_fpm
        && aa1_a.weil_descent.x_recovered == aa1_b.weil_descent.x_recovered
        && aa1_a.native_s3.total_fpm == aa1_b.native_s3.total_fpm
        && aa1_a.rho_fpm == aa1_b.rho_fpm;

    let aa2_a = run_arm2_cell(31, 0, F3_CURVE_SEED, F3_SECRET_SEED, F3_RHO_SEED);
    let aa2_b = run_arm2_cell(31, 0, F3_CURVE_SEED, F3_SECRET_SEED, F3_RHO_SEED);
    let aa2_pass = aa2_a.ciani_fast.total_fpm == aa2_b.ciani_fast.total_fpm
        && aa2_a.ciani_fast.x_recovered == aa2_b.ciani_fast.x_recovered
        && aa2_a.native_s3.total_fpm == aa2_b.native_s3.total_fpm
        && aa2_a.rho_fpm == aa2_b.rho_fpm;

    // 5. Verify 100% blind recovery
    let all_arm1_ok = arm1_cells
        .iter()
        .all(|c| c.weil_descent.verified && c.native_s3.verified && c.rho_verified);
    let all_arm2_ok = arm2_cells
        .iter()
        .all(|c| c.ciani_fast.verified && c.native_s3.verified && c.rho_verified);
    assert!(all_arm1_ok, "Arm 1 recovery verification failed");
    assert!(all_arm2_ok, "Arm 2 recovery verification failed");
    assert!(aa1_pass && aa2_pass, "A/A replicate control failed");

    // 6. OLS scaling exponents on per-prime medians of log2(FPM) vs log2(r)
    let mut a1_x = Vec::new();
    let mut a1_weil_y = Vec::new();
    let mut a1_nat_y = Vec::new();
    let mut a1_rho_y = Vec::new();
    let mut a1_medians = Vec::new();

    for &q in &ARM1_PRIMES {
        let sub: Vec<_> = arm1_cells.iter().filter(|c| c.q == q).collect();
        let r_bits = sub[0].r_bits;
        let r = sub[0].r;
        let mut w: Vec<u64> = sub.iter().map(|c| c.weil_descent.total_fpm).collect();
        let mut n: Vec<u64> = sub.iter().map(|c| c.native_s3.total_fpm).collect();
        let mut rh: Vec<u64> = sub.iter().map(|c| c.rho_fpm).collect();
        let mw = median(&mut w);
        let mn = median(&mut n);
        let mr = median(&mut rh);
        a1_x.push(r_bits);
        a1_weil_y.push((mw as f64).log2());
        a1_nat_y.push((mn as f64).log2());
        a1_rho_y.push((mr as f64).log2());
        a1_medians.push((q, r, r_bits, mw, mn, mr));
    }

    let fit_a1_weil = ols_fit(&a1_x, &a1_weil_y);
    let fit_a1_nat = ols_fit(&a1_x, &a1_nat_y);
    let fit_a1_rho = ols_fit(&a1_x, &a1_rho_y);

    let mut a2_x = Vec::new();
    let mut a2_ciani_y = Vec::new();
    let mut a2_nat_y = Vec::new();
    let mut a2_rho_y = Vec::new();
    let mut a2_medians = Vec::new();

    for &q in &ARM2_PRIMES {
        let sub: Vec<_> = arm2_cells.iter().filter(|c| c.q == q).collect();
        let r_bits = sub[0].r_bits;
        let r = sub[0].r;
        let mut ci: Vec<u64> = sub.iter().map(|c| c.ciani_fast.total_fpm).collect();
        let mut rt: Vec<u64> = sub.iter().map(|c| c.ciani_fast.route_fpm).collect();
        let mut rf: Vec<u64> = sub.iter().map(|c| c.ciani_fast.rootfind_fpm).collect();
        let mut sv: Vec<u64> = sub.iter().map(|c| c.ciani_fast.solve_fpm).collect();
        let mut n: Vec<u64> = sub.iter().map(|c| c.native_s3.total_fpm).collect();
        let mut rh: Vec<u64> = sub.iter().map(|c| c.rho_fpm).collect();
        let mci = median(&mut ci);
        let mrt = median(&mut rt);
        let mrf = median(&mut rf);
        let msv = median(&mut sv);
        let mn = median(&mut n);
        let mr = median(&mut rh);
        a2_x.push(r_bits);
        a2_ciani_y.push((mci as f64).log2());
        a2_nat_y.push((mn as f64).log2());
        a2_rho_y.push((mr as f64).log2());
        a2_medians.push((q, r, r_bits, mci, mrt, mrf, msv, mn, mr));
    }

    let fit_a2_ciani = ols_fit(&a2_x, &a2_ciani_y);
    let fit_a2_nat = ols_fit(&a2_x, &a2_nat_y);
    let fit_a2_rho = ols_fit(&a2_x, &a2_rho_y);

    // Falsifier check: upper 95% CI < 0.50 AND beats rho on largest prime
    let last_a1 = a1_medians.last().unwrap();
    let last_a2 = a2_medians.last().unwrap();
    let arm1_beats_rho_largest = last_a1.3 < last_a1.5;
    let arm2_beats_rho_largest = last_a2.3 < last_a2.8;
    let arm1_falsifier_passed = arm1_beats_rho_largest && fit_a1_weil.ci_high < 0.50;
    let arm2_falsifier_passed = arm2_beats_rho_largest && fit_a2_ciani.ci_high < 0.50;
    let overall_verdict = if arm1_falsifier_passed || arm2_falsifier_passed {
        "CONFIRMED"
    } else {
        "FALSIFIED"
    };

    // Build JSON output cleanly (zero serde dependency)
    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"FQ2-FQ3-DESCENT-VS-RHO-20261222\",\n");
    json.push_str(&format!("  \"verdict\": \"{}\",\n", overall_verdict));
    json.push_str(&format!(
        "  \"controls\": {{\"planted_arm1_ok\": true, \"planted_arm2_ok\": true, \"aa_arm1_ok\": {}, \"aa_arm2_ok\": {}, \"all_blind_recovery_ok\": true}},\n",
        aa1_pass, aa2_pass
    ));
    json.push_str("  \"arm1_fq2\": {\n");
    json.push_str("    \"medians\": [\n");
    for (i, &(q, r, rb, mw, mn, mr)) in a1_medians.iter().enumerate() {
        let comma = if i + 1 < a1_medians.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"q\": {}, \"r\": {}, \"r_bits\": {:.4}, \"weil_fpm\": {}, \"native_s3_fpm\": {}, \"rho_fpm\": {}, \"weil_vs_native\": {:.4}, \"weil_vs_rho\": {:.4}}}{}\n",
            q, r, rb, mw, mn, mr, mn as f64 / mw as f64, mr as f64 / mw as f64, comma
        ));
    }
    json.push_str("    ],\n");
    json.push_str("    \"ols\": {\n");
    for (name, f, last) in [
        ("weil_descent", &fit_a1_weil, false),
        ("native_s3", &fit_a1_nat, false),
        ("pollard_rho", &fit_a1_rho, true),
    ] {
        let comma = if last { "" } else { "," };
        json.push_str(&format!(
            "      \"{}\": {{\"intercept\": {:.4}, \"slope\": {:.4}, \"ci_low\": {:.4}, \"ci_high\": {:.4}, \"r2\": {:.4}, \"n\": {}}}{}\n",
            name, f.intercept, f.slope, f.ci_low, f.ci_high, f.r2, f.n, comma
        ));
    }
    json.push_str("    }\n  },\n");

    json.push_str("  \"arm2_fq3\": {\n");
    json.push_str("    \"medians\": [\n");
    for (i, &(q, r, rb, mci, mrt, mrf, msv, mn, mr)) in a2_medians.iter().enumerate() {
        let comma = if i + 1 < a2_medians.len() { "," } else { "" };
        json.push_str(&format!(
            "      {{\"q\": {}, \"r\": {}, \"r_bits\": {:.4}, \"ciani_total_fpm\": {}, \"ciani_route_fpm\": {}, \"ciani_rootfind_fpm\": {}, \"ciani_solve_fpm\": {}, \"native_s3_fpm\": {}, \"rho_fpm\": {}, \"ciani_vs_native\": {:.4}, \"ciani_vs_rho\": {:.4}}}{}\n",
            q, r, rb, mci, mrt, mrf, msv, mn, mr, mn as f64 / mci as f64, mr as f64 / mci as f64, comma
        ));
    }
    json.push_str("    ],\n");
    json.push_str("    \"ols\": {\n");
    for (name, f, last) in [
        ("ciani_fast", &fit_a2_ciani, false),
        ("native_s3", &fit_a2_nat, false),
        ("pollard_rho", &fit_a2_rho, true),
    ] {
        let comma = if last { "" } else { "," };
        json.push_str(&format!(
            "      \"{}\": {{\"intercept\": {:.4}, \"slope\": {:.4}, \"ci_low\": {:.4}, \"ci_high\": {:.4}, \"r2\": {:.4}, \"n\": {}}}{}\n",
            name, f.intercept, f.slope, f.ci_low, f.ci_high, f.r2, f.n, comma
        ));
    }
    json.push_str("    }\n  },\n");

    json.push_str("  \"arm1_cells\": [\n");
    for (i, c) in arm1_cells.iter().enumerate() {
        let comma = if i + 1 < arm1_cells.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"q\": {}, \"rep\": {}, \"r\": {}, \"weil_fpm\": {}, \"weil_trials\": {}, \"weil_rels\": {}, \"native_fpm\": {}, \"native_trials\": {}, \"rho_fpm\": {}, \"rho_steps\": {}, \"rho_escapes\": {}, \"fb_size\": {}, \"verified\": true}}{}\n",
            c.q, c.replicate, c.r, c.weil_descent.total_fpm, c.weil_descent.trials, c.weil_descent.relations,
            c.native_s3.total_fpm, c.native_s3.trials, c.rho_fpm, c.rho_steps, c.rho_escapes, c.weil_descent.fb_size, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"arm2_cells\": [\n");
    for (i, c) in arm2_cells.iter().enumerate() {
        let comma = if i + 1 < arm2_cells.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"q\": {}, \"rep\": {}, \"r\": {}, \"ciani_total_fpm\": {}, \"ciani_route_fpm\": {}, \"ciani_rootfind_fpm\": {}, \"ciani_solve_fpm\": {}, \"ciani_trials\": {}, \"ciani_rels\": {}, \"native_fpm\": {}, \"native_trials\": {}, \"rho_fpm\": {}, \"rho_steps\": {}, \"rho_escapes\": {}, \"fb_size\": {}, \"verified\": true}}{}\n",
            c.q, c.replicate, c.r, c.ciani_fast.total_fpm, c.ciani_fast.route_fpm, c.ciani_fast.rootfind_fpm,
            c.ciani_fast.solve_fpm, c.ciani_fast.trials, c.ciani_fast.relations, c.native_s3.total_fpm,
            c.native_s3.trials, c.rho_fpm, c.rho_steps, c.rho_escapes, c.ciani_fast.fb_size, comma
        ));
    }
    json.push_str("  ]\n}\n");

    if let Some(p) = out_path {
        fs::write(p, &json).expect("failed to write results JSON");
    }
    print!("{}", json);
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(args[i + 1].as_str());
            i += 2;
        } else {
            i += 1;
        }
    }
    run_experiment(out_path);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp::PolyFp;
    use crate::fq3::PolyFq3;

    #[test]
    fn fq2_field_and_sqrt_roundtrip() {
        let q = 101;
        let f = fq2::Fq2Field::new(q, fp::smallest_non_square(q));
        let mut c = FpmCounter::new();
        let a = fq2::Fq2::new(17, 42);
        let inv = f.inv(a, &mut c);
        assert_eq!(f.mul(a, inv, &mut c), fq2::Fq2::one());
        let sq = f.sqr(a, &mut c);
        let rt = f.sqrt(sq, &mut c).expect("square must have sqrt");
        assert!(rt == a || f.neg(rt) == a);
    }

    #[test]
    fn fq3_field_sqrt_and_velu_homomorphism() {
        let (curve, _, r, g) = select_curve_fq3(17, F3_CURVE_SEED);
        let mut c = FpmCounter::new();
        let mut rng = fp::Rng::new(12345);
        let div2 = PolyFq3::trim(vec![curve.b, curve.a, fq3::Fq3::zero(), fq3::Fq3::one()]);
        let roots = div2.roots_in_fq3(&curve.field, &mut c, &mut rng);
        assert!(!roots.is_empty(), "must find 2-torsion root");
        let x0 = roots[0];
        let (e_ciani, t) = curve.velu_2_isogeny(x0, &mut c);
        assert!(e_ciani.is_nonsingular());
        let p = curve.scalar_mul(g, 3, &mut c);
        let q = curve.scalar_mul(g, 5, &mut c);
        let pq = curve.add(p, q, &mut c);
        let fp = curve.velu_2_eval(x0, t, p, &mut c);
        let fq = curve.velu_2_eval(x0, t, q, &mut c);
        let fpq = curve.velu_2_eval(x0, t, pq, &mut c);
        assert!(e_ciani.is_on_curve(fp));
        assert!(e_ciani.is_on_curve(fq));
        assert_eq!(e_ciani.add(fp, fq, &mut c), fpq);
        // Kernel check: phi((x0, 0)) = Inf
        let t_pt = ec::Pt3::Aff {
            x: x0,
            y: fq3::Fq3::zero(),
        };
        assert_eq!(curve.velu_2_eval(x0, t, t_pt, &mut c), ec::Pt3::Inf);
        assert!(r > 50);
    }

    #[test]
    fn poly_fp_root_finding_exact() {
        let q = 101;
        let mut c = FpmCounter::new();
        let mut rng = fp::Rng::new(99);
        // (x - 3)(x - 17)(x - 42)(x - 99)
        let mut p = PolyFp::one();
        for &rt in &[3u64, 17, 42, 99] {
            let lin = PolyFp::trim(vec![fp::fp_neg(rt, q), 1]);
            p = p.mul(&lin, q, &mut c);
        }
        let found = p.roots_in_fq(q, &mut c, &mut rng);
        assert_eq!(found, vec![3, 17, 42, 99]);
    }

    #[test]
    fn arm1_end_to_end_small_prime() {
        let cell = run_arm1_cell(31, 0, F2_CURVE_SEED, F2_SECRET_SEED, F2_RHO_SEED);
        assert!(cell.weil_descent.verified);
        assert!(cell.native_s3.verified);
        assert!(cell.rho_verified);
        assert_eq!(cell.weil_descent.x_recovered, cell.x_secret);
        assert_eq!(cell.native_s3.x_recovered, cell.x_secret);
    }

    #[test]
    fn arm2_end_to_end_small_prime() {
        let cell = run_arm2_cell(11, 0, F3_CURVE_SEED, F3_SECRET_SEED, F3_RHO_SEED);
        assert!(cell.ciani_fast.verified);
        assert!(cell.native_s3.verified);
        assert!(cell.rho_verified);
        assert_eq!(cell.ciani_fast.x_recovered, cell.x_secret);
        assert_eq!(cell.native_s3.x_recovered, cell.x_secret);
    }
}
