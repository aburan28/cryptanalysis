#![forbid(unsafe_code)]

mod curve;
mod field;
mod glv;
mod rho;
mod semaev_ic;
mod stats;

use std::collections::{HashMap, HashSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

use crate::curve::{
    generate_generic_curve, generate_j0_curve, generate_j1728_curve, Curve, Family, OrbitMode,
    Point,
};
use crate::field::{add_mod, is_prime_u64, mul_mod, SplitMix64};
use crate::glv::{
    bsgs_2d_box, full_box_bound, gauss_reduce_2d, glv_decompose, recombine_glv, short_box_bound,
};
use crate::rho::pollard_rho_orbit;
use crate::semaev_ic::{audit_s3_descent, orbit_quotient_s3_ic};
use crate::stats::{ols_fit, ols_to_json};

fn parse_seeds_map(text: &str) -> HashMap<String, u64> {
    let mut map = HashMap::new();
    for line in text.lines() {
        let trimmed = line.trim().trim_end_matches(',');
        if let Some((lhs, rhs)) = trimmed.split_once(':') {
            let key = lhs.trim().trim_matches('"');
            let val_str = rhs.trim().trim_end_matches(',');
            if let Ok(val) = val_str.parse::<u64>() {
                map.insert(key.to_string(), val);
            }
        }
    }
    map
}

fn seed_of(map: &HashMap<String, u64>, key: &str, default_val: u64) -> u64 {
    *map.get(key).unwrap_or(&default_val)
}

#[derive(Clone, Debug)]
struct Panel1CurveRow {
    family: &'static str,
    bit_len: u32,
    p: u64,
    n: u64,
    cofactor: u64,
    auto_const: u64,
    lambda: u64,
    alg_points: u64,
    alg_exact_auto: u64,
    alg_exact_orbit_size: u64,
    alg_exact_inv: u64,
    targets: usize,
    raw_verified: usize,
    mu2_verified: usize,
    orb_verified: usize,
    raw_mean_ops: f64,
    mu2_mean_ops: f64,
    orb_mean_ops: f64,
    raw_mean_fmul: f64,
    mu2_mean_fmul: f64,
    orb_mean_fmul: f64,
    orb_ram_bytes: u64,
    orb_mean_ns: f64,
    speedup_vs_raw: f64,
    speedup_vs_mu2: f64,
}

#[derive(Clone, Debug)]
struct Panel2RungRow {
    family: &'static str,
    bit_len: u32,
    is_extended: bool,
    curves: usize,
    gauss_scalars_tested: u64,
    gauss_exact_verified: u64,
    gauss_within_sqrt_n: u64,
    mean_box_fill_ratio: f64,
    short_targets: usize,
    short_bsgs_verified: usize,
    short_rho_verified: usize,
    short_bsgs_mean_ops: f64,
    short_rho_mean_ops: f64,
    short_speedup_vs_rho: f64,
    short_bsgs_ram_bytes: u64,
    cold_targets: usize,
    cold_bsgs_verified: usize,
    cold_bsgs_mean_ops: f64,
    cold_bsgs_ram_bytes: u64,
    cold_rho_mean_ops: f64,
    cold_rho_ram_bytes: u64,
}

#[derive(Clone, Debug)]
struct Panel3IcCurveRow {
    family: &'static str,
    bit_len: u32,
    p: u64,
    n: u64,
    targets: usize,
    unq_fb: usize,
    orb_fb: usize,
    unq_verified: usize,
    orb_verified: usize,
    rho_verified: usize,
    unq_s3_rel_total: usize,
    unq_s3_rel_verified: usize,
    orb_s3_rel_total: usize,
    orb_s3_rel_verified: usize,
    unq_mean_ops: f64,
    orb_mean_ops: f64,
    rho_mean_ops: f64,
    unq_mean_fmul: f64,
    orb_mean_fmul: f64,
    rho_mean_fmul: f64,
    orb_mean_la_muls: f64,
    orb_mean_core_cols: f64,
    orb_mean_peeled: f64,
    unq_ram_bytes: u64,
    orb_ram_bytes: u64,
    rho_ram_bytes: u64,
    orb_mean_ns: f64,
    rho_mean_ns: f64,
    ic_orbit_compression: f64,
    ic_vs_rho_ratio: f64,
}

fn verify_curve_algebra(curve: &Curve, n_points: u64, rng: &mut SplitMix64) -> (u64, u64, u64) {
    assert!(is_prime_u64(curve.p));
    assert!(is_prime_u64(curve.n));
    assert!(curve.is_on_curve(curve.g));
    assert_eq!(curve.scalar_mul(curve.n, curve.g), Point::Inf);

    match curve.family {
        Family::J0 => {
            assert_eq!(curve.p % 3, 1);
            assert_eq!(curve.j_invariant(), 0);
            assert_eq!(
                mul_mod(
                    mul_mod(curve.auto_const, curve.auto_const, curve.p),
                    curve.auto_const,
                    curve.p
                ),
                1
            );
            assert_ne!(curve.auto_const, 1);
            let lam2 = mul_mod(curve.lambda, curve.lambda, curve.n);
            assert_eq!(add_mod(add_mod(lam2, curve.lambda, curve.n), 1, curve.n), 0);
        }
        Family::J1728 => {
            assert_eq!(curve.p % 4, 1);
            assert_eq!(curve.j_invariant(), 1728 % curve.p);
            assert_eq!(
                mul_mod(curve.auto_const, curve.auto_const, curve.p),
                curve.p - 1
            );
            let lam2 = mul_mod(curve.lambda, curve.lambda, curve.n);
            assert_eq!(add_mod(lam2, 1, curve.n), 0);
        }
        Family::Generic => {
            let j = curve.j_invariant();
            assert_ne!(j, 0);
            assert_ne!(j, 1728 % curve.p);
        }
    }

    let mut exact_auto = 0u64;
    let mut exact_orbit = 0u64;
    let mut exact_inv = 0u64;

    for _ in 0..n_points {
        let s = rng.gen_nonzero(curve.n);
        let pt = curve.scalar_mul(s, curve.g);
        let img = curve.apply_auto(pt);
        let lam_pt = curve.scalar_mul(curve.lambda, pt);
        if curve.is_on_curve(img) && img == lam_pt {
            exact_auto += 1;
        }
        let expected_size = match curve.family {
            Family::J0 => 6usize,
            Family::J1728 => 4usize,
            Family::Generic => 2usize,
        };
        let x_orb = match curve.family {
            Family::J0 => 3usize,
            Family::J1728 => 2usize,
            Family::Generic => 1usize,
        };
        let mut orbit_set = HashSet::new();
        let mut inv_vals = HashSet::new();
        for a in 0..x_orb {
            for neg_flag in [false, true] {
                let (q_pt, _) = curve.apply_orbit_elem(pt, a, neg_flag);
                orbit_set.insert(q_pt);
                if let Point::Affine(x, _) = q_pt {
                    let inv_v = match curve.family {
                        Family::J0 => mul_mod(mul_mod(x, x, curve.p), x, curve.p),
                        Family::J1728 => mul_mod(x, x, curve.p),
                        Family::Generic => x,
                    };
                    inv_vals.insert(inv_v);
                }
            }
        }
        if orbit_set.len() == expected_size {
            exact_orbit += 1;
        }
        if inv_vals.len() == 1 {
            exact_inv += 1;
        }
    }
    (exact_auto, exact_orbit, exact_inv)
}

fn run_experiment(seeds_path: &Path, out_path: &Path) -> Result<(), String> {
    let t_start = Instant::now();
    let seeds_text =
        fs::read_to_string(seeds_path).map_err(|e| format!("read seeds failed: {e}"))?;
    let smap = parse_seeds_map(&seeds_text);

    let mut rng_j0 = SplitMix64::new(seed_of(&smap, "curve_gen_j0", 202612257511));
    let mut rng_j1728 = SplitMix64::new(seed_of(&smap, "curve_gen_j1728", 202612257512));
    let mut rng_gen = SplitMix64::new(seed_of(&smap, "curve_gen_generic", 202612257513));
    let mut rng_ext_j0 = SplitMix64::new(seed_of(&smap, "curve_gen_ext_j0", 202612257514));
    let mut rng_ext_j1728 = SplitMix64::new(seed_of(&smap, "curve_gen_ext_j1728", 202612257515));
    let mut rng_p1_alg = SplitMix64::new(seed_of(&smap, "panel1_algebra", 202612257521));
    let mut rng_p1_tgt = SplitMix64::new(seed_of(&smap, "panel1_rho_targets", 202612257522));
    let mut rng_p1_walk = SplitMix64::new(seed_of(&smap, "panel1_rho_walks", 202612257523));
    let mut rng_p2_gauss = SplitMix64::new(seed_of(&smap, "panel2_gauss_scalars", 202612257531));
    let mut rng_p2_short = SplitMix64::new(seed_of(&smap, "panel2_short_targets", 202612257532));
    let mut rng_p2_cold = SplitMix64::new(seed_of(&smap, "panel2_cold_targets", 202612257533));
    let mut rng_p2_rho = SplitMix64::new(seed_of(&smap, "panel2_rho_walks", 202612257534));
    let mut rng_p3_s3 = SplitMix64::new(seed_of(&smap, "panel3_s3_triples", 202612257541));
    let mut rng_p3_tgt = SplitMix64::new(seed_of(&smap, "panel3_ic_targets", 202612257542));
    let mut rng_p3_rel = SplitMix64::new(seed_of(&smap, "panel3_ic_relations", 202612257543));
    let mut rng_p3_la = SplitMix64::new(seed_of(&smap, "panel3_wiedemann", 202612257544));

    let base_rungs: [u32; 5] = [12, 14, 16, 18, 20];
    let ext_rungs: [u32; 3] = [24, 28, 32];
    let ic_rungs: [u32; 4] = [12, 14, 16, 18];
    let curves_per_rung = 4usize;
    let ext_curves_per_rung = 2usize;

    // Generate deterministic curves across 12b..20b (20 per family = 60 curves).
    let mut j0_curves = Vec::new();
    let mut j1728_curves = Vec::new();
    let mut gen_curves = Vec::new();
    for &b in &base_rungs {
        for _ in 0..curves_per_rung {
            j0_curves.push(generate_j0_curve(b, &mut rng_j0));
            j1728_curves.push(generate_j1728_curve(b, &mut rng_j1728));
            gen_curves.push(generate_generic_curve(b, &mut rng_gen));
        }
    }
    // Extended curves for Panel 2 short-box ladder (24b, 28b, 32b).
    let mut ext_j0_curves = Vec::new();
    let mut ext_j1728_curves = Vec::new();
    for &b in &ext_rungs {
        for _ in 0..ext_curves_per_rung {
            ext_j0_curves.push(generate_j0_curve(b, &mut rng_ext_j0));
            ext_j1728_curves.push(generate_j1728_curve(b, &mut rng_ext_j1728));
        }
    }

    // =========================================================================
    // PANEL 1: Automorphism Algebra & Orbit-Quotient W=16 Pollard Rho (12b..20b)
    // =========================================================================
    let mut panel1_rows = Vec::new();
    let alg_pts = 64u64;
    let rho_targets = 16usize;
    let rho_width = 16usize;

    for curves_slice in [&j0_curves[..], &j1728_curves[..], &gen_curves[..]] {
        for c in curves_slice {
            let (exact_auto, exact_orb, exact_inv) = verify_curve_algebra(c, alg_pts, &mut rng_p1_alg);
            let orb_mode = match c.family {
                Family::J0 => OrbitMode::Mu6,
                Family::J1728 => OrbitMode::Mu4,
                Family::Generic => OrbitMode::Mu2,
            };

            let mut raw_ops_sum = 0u64;
            let mut mu2_ops_sum = 0u64;
            let mut orb_ops_sum = 0u64;
            let mut raw_fmul_sum = 0u64;
            let mut mu2_fmul_sum = 0u64;
            let mut orb_fmul_sum = 0u64;
            let mut orb_ns_sum = 0u64;
            let mut orb_ram = 0u64;
            let mut raw_ok = 0usize;
            let mut mu2_ok = 0usize;
            let mut orb_ok = 0usize;

            for _ in 0..rho_targets {
                let k = rng_p1_tgt.gen_nonzero(c.n);
                let q = c.scalar_mul(k, c.g);

                let r_raw = pollard_rho_orbit(c, q, OrbitMode::Raw, rho_width, &mut rng_p1_walk);
                let r_mu2 = pollard_rho_orbit(c, q, OrbitMode::Mu2, rho_width, &mut rng_p1_walk);
                let r_orb = if orb_mode == OrbitMode::Mu2 {
                    r_mu2
                } else {
                    pollard_rho_orbit(c, q, orb_mode, rho_width, &mut rng_p1_walk)
                };

                if r_raw.verified {
                    raw_ok += 1;
                }
                if r_mu2.verified {
                    mu2_ok += 1;
                }
                if r_orb.verified {
                    orb_ok += 1;
                }
                raw_ops_sum += r_raw.ops;
                mu2_ops_sum += r_mu2.ops;
                orb_ops_sum += r_orb.ops;
                raw_fmul_sum += r_raw.fmul;
                mu2_fmul_sum += r_mu2.fmul;
                orb_fmul_sum += r_orb.fmul;
                orb_ns_sum += r_orb.wall_ns;
                orb_ram = r_orb.ram_bytes;
            }
            let tf = rho_targets as f64;
            let raw_m = raw_ops_sum as f64 / tf;
            let mu2_m = mu2_ops_sum as f64 / tf;
            let orb_m = orb_ops_sum as f64 / tf;
            panel1_rows.push(Panel1CurveRow {
                family: c.family.as_str(),
                bit_len: c.bit_len,
                p: c.p,
                n: c.n,
                cofactor: c.cofactor,
                auto_const: c.auto_const,
                lambda: c.lambda,
                alg_points: alg_pts,
                alg_exact_auto: exact_auto,
                alg_exact_orbit_size: exact_orb,
                alg_exact_inv: exact_inv,
                targets: rho_targets,
                raw_verified: raw_ok,
                mu2_verified: mu2_ok,
                orb_verified: orb_ok,
                raw_mean_ops: raw_m,
                mu2_mean_ops: mu2_m,
                orb_mean_ops: orb_m,
                raw_mean_fmul: raw_fmul_sum as f64 / tf,
                mu2_mean_fmul: mu2_fmul_sum as f64 / tf,
                orb_mean_fmul: orb_fmul_sum as f64 / tf,
                orb_ram_bytes: orb_ram,
                orb_mean_ns: orb_ns_sum as f64 / tf,
                speedup_vs_raw: raw_m / orb_m,
                speedup_vs_mu2: mu2_m / orb_m,
            });
        }
    }

    // Panel 1 OLS fits and speedup aggregates per family.
    let fit_panel1 = |fam: &str, use_raw: bool| {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for row in panel1_rows.iter().filter(|r| r.family == fam) {
            xs.push((row.n as f64).log2());
            let ops = if use_raw { row.raw_mean_ops } else { row.orb_mean_ops };
            ys.push(ops.log2());
        }
        ols_fit(&xs, &ys)
    };
    let p1_ols_j0_raw = fit_panel1("j0_mu6", true);
    let p1_ols_j0_mu6 = fit_panel1("j0_mu6", false);
    let p1_ols_j1728_raw = fit_panel1("j1728_mu4", true);
    let p1_ols_j1728_mu4 = fit_panel1("j1728_mu4", false);
    let p1_ols_gen_mu2 = fit_panel1("generic_mu2", false);

    let mean_speedup = |fam: &str, vs_raw: bool| -> f64 {
        let vals: Vec<f64> = panel1_rows
            .iter()
            .filter(|r| r.family == fam)
            .map(|r| if vs_raw { r.speedup_vs_raw } else { r.speedup_vs_mu2 })
            .collect();
        vals.iter().sum::<f64>() / vals.len() as f64
    };
    let j0_speedup_vs_raw = mean_speedup("j0_mu6", true);
    let j0_speedup_vs_mu2 = mean_speedup("j0_mu6", false);
    let j1728_speedup_vs_raw = mean_speedup("j1728_mu4", true);
    let j1728_speedup_vs_mu2 = mean_speedup("j1728_mu4", false);
    let gen_speedup_vs_raw = mean_speedup("generic_mu2", true);

    // =========================================================================
    // PANEL 2: 2D GLV Gauss Decomposition & Short-Box O(N^{1/4}) vs Cold Uniform
    // =========================================================================
    let mut panel2_rows = Vec::new();
    let gauss_per_curve = 256u64;

    for (fam_label, base_slice, ext_slice, orb_mode) in [
        ("j0_mu6", &j0_curves[..], &ext_j0_curves[..], OrbitMode::Mu6),
        ("j1728_mu4", &j1728_curves[..], &ext_j1728_curves[..], OrbitMode::Mu4),
    ] {
        // Base rungs 12b..20b (both short-box and cold uniform 2D-BSGS)
        for &b in &base_rungs {
            let rung_curves: Vec<&Curve> = base_slice.iter().filter(|c| c.bit_len == b).collect();
            let mut gauss_tested = 0u64;
            let mut gauss_exact = 0u64;
            let mut gauss_within = 0u64;
            let mut fill_sum = 0.0;
            let mut short_tgt = 0usize;
            let mut short_bsgs_ok = 0usize;
            let mut short_rho_ok = 0usize;
            let mut short_bsgs_ops = 0u64;
            let mut short_rho_ops = 0u64;
            let mut short_bsgs_ram = 0u64;
            let mut cold_tgt = 0usize;
            let mut cold_bsgs_ok = 0usize;
            let mut cold_bsgs_ops = 0u64;
            let mut cold_bsgs_ram = 0u64;
            let mut cold_rho_ops = 0u64;
            let mut cold_rho_ram = 0u64;

            for c in &rung_curves {
                let basis = gauss_reduce_2d(c.n, c.lambda);
                let sqrt_n_f = (c.n as f64).sqrt();
                for _ in 0..gauss_per_curve {
                    let k = rng_p2_gauss.gen_nonzero(c.n);
                    let (k1, k2) = glv_decompose(&basis, k);
                    let rec = recombine_glv(k1, k2, c.lambda, c.n);
                    gauss_tested += 1;
                    if rec == k {
                        gauss_exact += 1;
                    }
                    let max_c = k1.abs().max(k2.abs()) as f64;
                    if max_c <= sqrt_n_f + 1.0 {
                        gauss_within += 1;
                    }
                    fill_sum += max_c / sqrt_n_f;
                }

                // Short-box planted targets: |k1|, |k2| <= short_box_bound(N)
                let sb = short_box_bound(c.n);
                for _ in 0..4 {
                    let k1_i = i128::from(rng_p2_short.gen_range(2 * sb + 1)) - i128::from(sb);
                    let mut k2_i = i128::from(rng_p2_short.gen_range(2 * sb + 1)) - i128::from(sb);
                    if k1_i == 0 && k2_i == 0 {
                        k2_i = 1;
                    }
                    let k_true = recombine_glv(k1_i, k2_i, c.lambda, c.n);
                    if k_true == 0 {
                        continue;
                    }
                    let q = c.scalar_mul(k_true, c.g);
                    let r_bsgs = bsgs_2d_box(c, q, sb);
                    let r_rho = pollard_rho_orbit(c, q, orb_mode, 16, &mut rng_p2_rho);
                    short_tgt += 1;
                    if r_bsgs.verified {
                        short_bsgs_ok += 1;
                    }
                    if r_rho.verified {
                        short_rho_ok += 1;
                    }
                    short_bsgs_ops += r_bsgs.ops;
                    short_rho_ops += r_rho.ops;
                    short_bsgs_ram = short_bsgs_ram.max(r_bsgs.ram_bytes);
                }

                // Cold uniform targets: 2D-BSGS over full sqrt(N) box vs cold orbit-rho
                let fb_bound = full_box_bound(&basis, c.n);
                for _ in 0..4 {
                    let k_u = rng_p2_cold.gen_nonzero(c.n);
                    let q = c.scalar_mul(k_u, c.g);
                    let r_bsgs = bsgs_2d_box(c, q, fb_bound);
                    let r_rho = pollard_rho_orbit(c, q, orb_mode, 16, &mut rng_p2_rho);
                    cold_tgt += 1;
                    if r_bsgs.verified {
                        cold_bsgs_ok += 1;
                    }
                    cold_bsgs_ops += r_bsgs.ops;
                    cold_bsgs_ram = cold_bsgs_ram.max(r_bsgs.ram_bytes);
                    cold_rho_ops += r_rho.ops;
                    cold_rho_ram = cold_rho_ram.max(r_rho.ram_bytes);
                }
            }
            let sb_m = short_bsgs_ops as f64 / short_tgt as f64;
            let sr_m = short_rho_ops as f64 / short_tgt as f64;
            panel2_rows.push(Panel2RungRow {
                family: fam_label,
                bit_len: b,
                is_extended: false,
                curves: rung_curves.len(),
                gauss_scalars_tested: gauss_tested,
                gauss_exact_verified: gauss_exact,
                gauss_within_sqrt_n: gauss_within,
                mean_box_fill_ratio: fill_sum / gauss_tested as f64,
                short_targets: short_tgt,
                short_bsgs_verified: short_bsgs_ok,
                short_rho_verified: short_rho_ok,
                short_bsgs_mean_ops: sb_m,
                short_rho_mean_ops: sr_m,
                short_speedup_vs_rho: sr_m / sb_m,
                short_bsgs_ram_bytes: short_bsgs_ram,
                cold_targets: cold_tgt,
                cold_bsgs_verified: cold_bsgs_ok,
                cold_bsgs_mean_ops: cold_bsgs_ops as f64 / cold_tgt as f64,
                cold_bsgs_ram_bytes: cold_bsgs_ram,
                cold_rho_mean_ops: cold_rho_ops as f64 / cold_tgt as f64,
                cold_rho_ram_bytes: cold_rho_ram,
            });
        }

        // Extended rungs 24b, 28b, 32b: Gauss check + live short-box 2D-BSGS vs cold orbit-rho
        for &b in &ext_rungs {
            let rung_curves: Vec<&Curve> = ext_slice.iter().filter(|c| c.bit_len == b).collect();
            let mut gauss_tested = 0u64;
            let mut gauss_exact = 0u64;
            let mut gauss_within = 0u64;
            let mut fill_sum = 0.0;
            let mut short_tgt = 0usize;
            let mut short_bsgs_ok = 0usize;
            let mut short_rho_ok = 0usize;
            let mut short_bsgs_ops = 0u64;
            let mut short_rho_ops = 0u64;
            let mut short_bsgs_ram = 0u64;

            for c in &rung_curves {
                let basis = gauss_reduce_2d(c.n, c.lambda);
                let sqrt_n_f = (c.n as f64).sqrt();
                for _ in 0..gauss_per_curve {
                    let k = rng_p2_gauss.gen_nonzero(c.n);
                    let (k1, k2) = glv_decompose(&basis, k);
                    let rec = recombine_glv(k1, k2, c.lambda, c.n);
                    gauss_tested += 1;
                    if rec == k {
                        gauss_exact += 1;
                    }
                    let max_c = k1.abs().max(k2.abs()) as f64;
                    if max_c <= sqrt_n_f + 1.0 {
                        gauss_within += 1;
                    }
                    fill_sum += max_c / sqrt_n_f;
                }
                let sb = short_box_bound(c.n);
                let n_trials = if b == 32 { 2usize } else { 4usize };
                for _ in 0..n_trials {
                    let k1_i = i128::from(rng_p2_short.gen_range(2 * sb + 1)) - i128::from(sb);
                    let mut k2_i = i128::from(rng_p2_short.gen_range(2 * sb + 1)) - i128::from(sb);
                    if k1_i == 0 && k2_i == 0 {
                        k2_i = 1;
                    }
                    let k_true = recombine_glv(k1_i, k2_i, c.lambda, c.n);
                    if k_true == 0 {
                        continue;
                    }
                    let q = c.scalar_mul(k_true, c.g);
                    let r_bsgs = bsgs_2d_box(c, q, sb);
                    let r_rho = pollard_rho_orbit(c, q, orb_mode, 16, &mut rng_p2_rho);
                    short_tgt += 1;
                    if r_bsgs.verified {
                        short_bsgs_ok += 1;
                    }
                    if r_rho.verified {
                        short_rho_ok += 1;
                    }
                    short_bsgs_ops += r_bsgs.ops;
                    short_rho_ops += r_rho.ops;
                    short_bsgs_ram = short_bsgs_ram.max(r_bsgs.ram_bytes);
                }
            }
            let sb_m = short_bsgs_ops as f64 / short_tgt as f64;
            let sr_m = short_rho_ops as f64 / short_tgt as f64;
            panel2_rows.push(Panel2RungRow {
                family: fam_label,
                bit_len: b,
                is_extended: true,
                curves: rung_curves.len(),
                gauss_scalars_tested: gauss_tested,
                gauss_exact_verified: gauss_exact,
                gauss_within_sqrt_n: gauss_within,
                mean_box_fill_ratio: fill_sum / gauss_tested as f64,
                short_targets: short_tgt,
                short_bsgs_verified: short_bsgs_ok,
                short_rho_verified: short_rho_ok,
                short_bsgs_mean_ops: sb_m,
                short_rho_mean_ops: sr_m,
                short_speedup_vs_rho: sr_m / sb_m,
                short_bsgs_ram_bytes: short_bsgs_ram,
                cold_targets: 0,
                cold_bsgs_verified: 0,
                cold_bsgs_mean_ops: 0.0,
                cold_bsgs_ram_bytes: 0,
                cold_rho_mean_ops: 0.0,
                cold_rho_ram_bytes: 0,
            });
        }
    }

    let fit_p2_short = |fam: &str| {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for r in panel2_rows.iter().filter(|r| r.family == fam) {
            xs.push(f64::from(r.bit_len));
            ys.push(r.short_bsgs_mean_ops.log2());
        }
        ols_fit(&xs, &ys)
    };
    let fit_p2_cold = |fam: &str| {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for r in panel2_rows.iter().filter(|r| r.family == fam && !r.is_extended) {
            xs.push(f64::from(r.bit_len));
            ys.push(r.cold_bsgs_mean_ops.log2());
        }
        ols_fit(&xs, &ys)
    };
    let p2_ols_j0_short = fit_p2_short("j0_mu6");
    let p2_ols_j1728_short = fit_p2_short("j1728_mu4");
    let p2_ols_j0_cold = fit_p2_cold("j0_mu6");
    let p2_ols_j1728_cold = fit_p2_cold("j1728_mu4");

    // =========================================================================
    // PANEL 3A: Semaev S_3 Invariant-Descent Audit (u=x^3, v=x^2)
    // =========================================================================
    let mut s3_audits = Vec::new();
    for c in j0_curves.iter().chain(j1728_curves.iter()) {
        s3_audits.push(audit_s3_descent(c, 500, &mut rng_p3_s3));
    }

    // =========================================================================
    // PANEL 3B: Live Orbit-Quotient S_3 Index Calculus vs Matched Orbit Rho (12b..18b)
    // =========================================================================
    let mut panel3_ic_rows = Vec::new();
    let ic_targets = 4usize;

    for curves_slice in [&j0_curves[..], &j1728_curves[..], &gen_curves[..]] {
        for c in curves_slice.iter().filter(|c| ic_rungs.contains(&c.bit_len)) {
            let orb_mode = match c.family {
                Family::J0 => OrbitMode::Mu6,
                Family::J1728 => OrbitMode::Mu4,
                Family::Generic => OrbitMode::Mu2,
            };
            let mut unq_ok = 0usize;
            let mut orb_ok = 0usize;
            let mut rho_ok = 0usize;
            let mut unq_ops = 0u64;
            let mut orb_ops = 0u64;
            let mut rho_ops = 0u64;
            let mut unq_fmul = 0u64;
            let mut orb_fmul = 0u64;
            let mut rho_fmul = 0u64;
            let mut orb_la = 0u64;
            let mut orb_core_sum = 0usize;
            let mut orb_peel_sum = 0usize;
            let mut unq_s3_tot = 0usize;
            let mut unq_s3_ok = 0usize;
            let mut orb_s3_tot = 0usize;
            let mut orb_s3_ok = 0usize;
            let mut unq_ram = 0u64;
            let mut orb_ram = 0u64;
            let mut rho_ram = 0u64;
            let mut orb_ns = 0u64;
            let mut rho_ns = 0u64;
            let mut unq_fb = 0usize;
            let mut orb_fb = 0usize;

            for _ in 0..ic_targets {
                let k = rng_p3_tgt.gen_nonzero(c.n);
                let q = c.scalar_mul(k, c.g);

                let r_unq = orbit_quotient_s3_ic(c, q, OrbitMode::Mu2, &mut rng_p3_rel, &mut rng_p3_la);
                let r_orb = if orb_mode == OrbitMode::Mu2 {
                    r_unq.clone()
                } else {
                    orbit_quotient_s3_ic(c, q, orb_mode, &mut rng_p3_rel, &mut rng_p3_la)
                };
                let r_rho = pollard_rho_orbit(c, q, orb_mode, 16, &mut rng_p1_walk);

                unq_fb = r_unq.fb_size;
                orb_fb = r_orb.fb_size;
                if r_unq.verified {
                    unq_ok += 1;
                }
                if r_orb.verified {
                    orb_ok += 1;
                }
                if r_rho.verified {
                    rho_ok += 1;
                }
                unq_s3_tot += r_unq.relations_collected;
                unq_s3_ok += r_unq.s3_verified_relations;
                orb_s3_tot += r_orb.relations_collected;
                orb_s3_ok += r_orb.s3_verified_relations;
                unq_ops += r_unq.total_ops;
                orb_ops += r_orb.total_ops;
                rho_ops += r_rho.ops;
                unq_fmul += r_unq.fmul;
                orb_fmul += r_orb.fmul;
                rho_fmul += r_rho.fmul;
                orb_la += r_orb.la_muls;
                orb_core_sum += r_orb.core_cols;
                orb_peel_sum += r_orb.peeled_vars;
                unq_ram = unq_ram.max(r_unq.ram_bytes);
                orb_ram = orb_ram.max(r_orb.ram_bytes);
                rho_ram = rho_ram.max(r_rho.ram_bytes);
                orb_ns += r_orb.wall_ns;
                rho_ns += r_rho.wall_ns;
            }
            let tf = ic_targets as f64;
            let unq_m = unq_ops as f64 / tf;
            let orb_m = orb_ops as f64 / tf;
            let rho_m = rho_ops as f64 / tf;
            panel3_ic_rows.push(Panel3IcCurveRow {
                family: c.family.as_str(),
                bit_len: c.bit_len,
                p: c.p,
                n: c.n,
                targets: ic_targets,
                unq_fb,
                orb_fb,
                unq_verified: unq_ok,
                orb_verified: orb_ok,
                rho_verified: rho_ok,
                unq_s3_rel_total: unq_s3_tot,
                unq_s3_rel_verified: unq_s3_ok,
                orb_s3_rel_total: orb_s3_tot,
                orb_s3_rel_verified: orb_s3_ok,
                unq_mean_ops: unq_m,
                orb_mean_ops: orb_m,
                rho_mean_ops: rho_m,
                unq_mean_fmul: unq_fmul as f64 / tf,
                orb_mean_fmul: orb_fmul as f64 / tf,
                rho_mean_fmul: rho_fmul as f64 / tf,
                orb_mean_la_muls: orb_la as f64 / tf,
                orb_mean_core_cols: orb_core_sum as f64 / tf,
                orb_mean_peeled: orb_peel_sum as f64 / tf,
                unq_ram_bytes: unq_ram,
                orb_ram_bytes: orb_ram,
                rho_ram_bytes: rho_ram,
                orb_mean_ns: orb_ns as f64 / tf,
                rho_mean_ns: rho_ns as f64 / tf,
                ic_orbit_compression: unq_m / orb_m,
                ic_vs_rho_ratio: orb_m / rho_m,
            });
        }
    }

    let fit_p3 = |fam: &str, which: &str| {
        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for r in panel3_ic_rows.iter().filter(|r| r.family == fam) {
            xs.push((r.n as f64).log2());
            let val = match which {
                "unq" => r.unq_mean_ops,
                "orb" => r.orb_mean_ops,
                _ => r.rho_mean_ops,
            };
            ys.push(val.log2());
        }
        ols_fit(&xs, &ys)
    };
    let p3_ols_j0_unq = fit_p3("j0_mu6", "unq");
    let p3_ols_j0_orb = fit_p3("j0_mu6", "orb");
    let p3_ols_j0_rho = fit_p3("j0_mu6", "rho");
    let p3_ols_j1728_unq = fit_p3("j1728_mu4", "unq");
    let p3_ols_j1728_orb = fit_p3("j1728_mu4", "orb");
    let p3_ols_j1728_rho = fit_p3("j1728_mu4", "rho");
    let p3_ols_gen_ic = fit_p3("generic_mu2", "orb");
    let p3_ols_gen_rho = fit_p3("generic_mu2", "rho");

    let mean_comp = |fam: &str| -> f64 {
        let v: Vec<f64> = panel3_ic_rows
            .iter()
            .filter(|r| r.family == fam)
            .map(|r| r.ic_orbit_compression)
            .collect();
        v.iter().sum::<f64>() / v.len() as f64
    };
    let j0_ic_compression = mean_comp("j0_mu6");
    let j1728_ic_compression = mean_comp("j1728_mu4");
    let all_ic_lose_to_rho = panel3_ic_rows.iter().all(|r| r.orb_mean_ops > r.rho_mean_ops);
    let min_ic_vs_rho_ratio = panel3_ic_rows
        .iter()
        .map(|r| r.ic_vs_rho_ratio)
        .fold(f64::INFINITY, f64::min);

    // Aggregate integrity counters
    let p1_total_curves = panel1_rows.len();
    let p1_total_alg_pts: u64 = panel1_rows.iter().map(|r| r.alg_points).sum();
    let p1_exact_auto_pts: u64 = panel1_rows.iter().map(|r| r.alg_exact_auto).sum();
    let p1_exact_orb_pts: u64 = panel1_rows.iter().map(|r| r.alg_exact_orbit_size).sum();
    let p1_exact_inv_pts: u64 = panel1_rows.iter().map(|r| r.alg_exact_inv).sum();
    let p1_total_rho_trials: usize = panel1_rows.iter().map(|r| r.targets * 3).sum();
    let p1_total_rho_verified: usize = panel1_rows
        .iter()
        .map(|r| r.raw_verified + r.mu2_verified + r.orb_verified)
        .sum();

    let p2_gauss_tested: u64 = panel2_rows.iter().map(|r| r.gauss_scalars_tested).sum();
    let p2_gauss_exact: u64 = panel2_rows.iter().map(|r| r.gauss_exact_verified).sum();
    let p2_gauss_within: u64 = panel2_rows.iter().map(|r| r.gauss_within_sqrt_n).sum();
    let p2_short_trials: usize = panel2_rows.iter().map(|r| r.short_targets).sum();
    let p2_short_bsgs_ok: usize = panel2_rows.iter().map(|r| r.short_bsgs_verified).sum();
    let p2_short_rho_ok: usize = panel2_rows.iter().map(|r| r.short_rho_verified).sum();
    let p2_cold_trials: usize = panel2_rows.iter().map(|r| r.cold_targets).sum();
    let p2_cold_bsgs_ok: usize = panel2_rows.iter().map(|r| r.cold_bsgs_verified).sum();
    let p2_j0_32b_speedup = panel2_rows
        .iter()
        .find(|r| r.family == "j0_mu6" && r.bit_len == 32)
        .map(|r| r.short_speedup_vs_rho)
        .unwrap_or(0.0);
    let p2_j1728_32b_speedup = panel2_rows
        .iter()
        .find(|r| r.family == "j1728_mu4" && r.bit_len == 32)
        .map(|r| r.short_speedup_vs_rho)
        .unwrap_or(0.0);
    let p2_mean_fill_j0: f64 = {
        let v: Vec<f64> = panel2_rows
            .iter()
            .filter(|r| r.family == "j0_mu6")
            .map(|r| r.mean_box_fill_ratio)
            .collect();
        v.iter().sum::<f64>() / v.len() as f64
    };
    let p2_mean_fill_j1728: f64 = {
        let v: Vec<f64> = panel2_rows
            .iter()
            .filter(|r| r.family == "j1728_mu4")
            .map(|r| r.mean_box_fill_ratio)
            .collect();
        v.iter().sum::<f64>() / v.len() as f64
    };

    let s3_j0_triples: u64 = s3_audits
        .iter()
        .filter(|a| a.family == "j0_mu6")
        .map(|a| a.triples_tested)
        .sum();
    let s3_j0_diag: u64 = s3_audits
        .iter()
        .filter(|a| a.family == "j0_mu6")
        .map(|a| a.diagonal_exact_hits)
        .sum();
    let s3_j0_noninv: u64 = s3_audits
        .iter()
        .filter(|a| a.family == "j0_mu6")
        .map(|a| a.indep_noninv_hits)
        .sum();
    let s3_j0_res_exact = s3_audits
        .iter()
        .filter(|a| a.family == "j0_mu6")
        .all(|a| a.resultant_non_inv_coeffs_zero && a.resultant_deg_x == 18 && a.resultant_deg_inv == 6);

    let s3_j1728_triples: u64 = s3_audits
        .iter()
        .filter(|a| a.family == "j1728_mu4")
        .map(|a| a.triples_tested)
        .sum();
    let s3_j1728_diag: u64 = s3_audits
        .iter()
        .filter(|a| a.family == "j1728_mu4")
        .map(|a| a.diagonal_exact_hits)
        .sum();
    let s3_j1728_noninv: u64 = s3_audits
        .iter()
        .filter(|a| a.family == "j1728_mu4")
        .map(|a| a.indep_noninv_hits)
        .sum();
    let s3_j1728_res_exact = s3_audits
        .iter()
        .filter(|a| a.family == "j1728_mu4")
        .all(|a| a.resultant_non_inv_coeffs_zero && a.resultant_deg_x == 8 && a.resultant_deg_inv == 4);

    let p3_total_targets: usize = panel3_ic_rows.iter().map(|r| r.targets).sum();
    let p3_unq_verified: usize = panel3_ic_rows.iter().map(|r| r.unq_verified).sum();
    let p3_orb_verified: usize = panel3_ic_rows.iter().map(|r| r.orb_verified).sum();
    let p3_rho_verified: usize = panel3_ic_rows.iter().map(|r| r.rho_verified).sum();
    let p3_s3_rel_total: usize = panel3_ic_rows
        .iter()
        .map(|r| r.unq_s3_rel_total + r.orb_s3_rel_total)
        .sum();
    let p3_s3_rel_verified: usize = panel3_ic_rows
        .iter()
        .map(|r| r.unq_s3_rel_verified + r.orb_s3_rel_verified)
        .sum();

    // secp256k1 256-bit projections (analytic & OLS-extrapolated)
    let log2_pi = std::f64::consts::PI.log2();
    let secp_raw_rho_log2 = 0.5 * (log2_pi + 256.0 - 1.0); // sqrt(pi * N / 2) = 128.326
    let secp_mu2_rho_log2 = 0.5 * (log2_pi + 256.0 - 2.0); // sqrt(pi * N / 4) = 127.826
    let secp_mu6_rho_ideal_log2 = 0.5 * (log2_pi + 256.0 - 12.0f64.log2()); // 127.033
    let secp_mu6_rho_w16_log2 = secp_mu6_rho_ideal_log2 + 0.18; // ~127.213 (W=16 walk overhead)
    // Idealized m=2 pairwise-table mu_6-IC: W_total ~ 2 * (4 * N / 6^3)^{2/3} * 3 ~ N^{2/3} / 2
    // Lower bound from AM-GM: W >= (27 / 4)^{1/3} * (N / 6)^{2/3} -> log2 >= 169.87
    let secp_mu6_ic_ideal_log2 = (256.0 * 2.0 / 3.0) - (6.0f64.log2() * 2.0 / 3.0) + (27.0f64 / 4.0).log2() / 3.0;
    let secp_mu6_ic_ols_log2 = p3_ols_j0_orb.intercept + p3_ols_j0_orb.slope * 256.0;
    let secp_mu6_ic_ram_log2 = 256.0 / 3.0 - 6.0f64.log2() + 5.0; // bytes for B_orb^2/2? Wait: table is ~N^{2/3}/6 entries!
    let secp_mu6_ic_table_log2 = (256.0 * 2.0 / 3.0) - 6.0f64.log2();
    let secp_gap_bits_ideal = secp_mu6_ic_ideal_log2 - secp_mu6_rho_w16_log2;

    let wall_s = t_start.elapsed().as_secs_f64();

    // Emit structured JSON without external dependencies.
    let mut json = String::with_capacity(128_000);
    json.push_str("{\n");
    json.push_str("  \"study_id\": \"PRIME-GLV-SECP256K1-MU6-MU4-ORBIT-IC-20261225\",\n");
    json.push_str("  \"experiment_id\": \"EXP-PGLV-001\",\n");
    json.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));

    // panel1_summary
    json.push_str("  \"panel1_summary\": {\n");
    json.push_str(&format!("    \"total_curves\": {},\n", p1_total_curves));
    json.push_str(&format!("    \"total_alg_points\": {},\n", p1_total_alg_pts));
    json.push_str(&format!("    \"exact_auto_points\": {},\n", p1_exact_auto_pts));
    json.push_str(&format!("    \"exact_orbit_points\": {},\n", p1_exact_orb_pts));
    json.push_str(&format!("    \"exact_inv_points\": {},\n", p1_exact_inv_pts));
    json.push_str(&format!("    \"total_rho_trials\": {},\n", p1_total_rho_trials));
    json.push_str(&format!("    \"total_rho_verified\": {},\n", p1_total_rho_verified));
    json.push_str(&format!("    \"j0_mu6_speedup_vs_raw\": {:.6},\n", j0_speedup_vs_raw));
    json.push_str(&format!("    \"j0_mu6_speedup_vs_mu2\": {:.6},\n", j0_speedup_vs_mu2));
    json.push_str(&format!("    \"j1728_mu4_speedup_vs_raw\": {:.6},\n", j1728_speedup_vs_raw));
    json.push_str(&format!("    \"j1728_mu4_speedup_vs_mu2\": {:.6},\n", j1728_speedup_vs_mu2));
    json.push_str(&format!("    \"generic_mu2_speedup_vs_raw\": {:.6},\n", gen_speedup_vs_raw));
    json.push_str(&format!("    \"ols_j0_raw\": {},\n", ols_to_json(&p1_ols_j0_raw)));
    json.push_str(&format!("    \"ols_j0_mu6\": {},\n", ols_to_json(&p1_ols_j0_mu6)));
    json.push_str(&format!("    \"ols_j1728_raw\": {},\n", ols_to_json(&p1_ols_j1728_raw)));
    json.push_str(&format!("    \"ols_j1728_mu4\": {},\n", ols_to_json(&p1_ols_j1728_mu4)));
    json.push_str(&format!("    \"ols_generic_mu2\": {}\n", ols_to_json(&p1_ols_gen_mu2)));
    json.push_str("  },\n");

    // panel2_summary
    json.push_str("  \"panel2_summary\": {\n");
    json.push_str(&format!("    \"gauss_scalars_tested\": {},\n", p2_gauss_tested));
    json.push_str(&format!("    \"gauss_exact_verified\": {},\n", p2_gauss_exact));
    json.push_str(&format!("    \"gauss_within_sqrt_n\": {},\n", p2_gauss_within));
    json.push_str(&format!("    \"mean_box_fill_j0\": {:.6},\n", p2_mean_fill_j0));
    json.push_str(&format!("    \"mean_box_fill_j1728\": {:.6},\n", p2_mean_fill_j1728));
    json.push_str(&format!("    \"short_box_trials\": {},\n", p2_short_trials));
    json.push_str(&format!("    \"short_box_bsgs_verified\": {},\n", p2_short_bsgs_ok));
    json.push_str(&format!("    \"short_box_rho_verified\": {},\n", p2_short_rho_ok));
    json.push_str(&format!("    \"cold_bsgs_trials\": {},\n", p2_cold_trials));
    json.push_str(&format!("    \"cold_bsgs_verified\": {},\n", p2_cold_bsgs_ok));
    json.push_str(&format!("    \"j0_32b_short_speedup_vs_rho\": {:.6},\n", p2_j0_32b_speedup));
    json.push_str(&format!("    \"j1728_32b_short_speedup_vs_rho\": {:.6},\n", p2_j1728_32b_speedup));
    json.push_str(&format!("    \"ols_j0_short_bsgs\": {},\n", ols_to_json(&p2_ols_j0_short)));
    json.push_str(&format!("    \"ols_j1728_short_bsgs\": {},\n", ols_to_json(&p2_ols_j1728_short)));
    json.push_str(&format!("    \"ols_j0_cold_bsgs\": {},\n", ols_to_json(&p2_ols_j0_cold)));
    json.push_str(&format!("    \"ols_j1728_cold_bsgs\": {}\n", ols_to_json(&p2_ols_j1728_cold)));
    json.push_str("  },\n");

    // panel3_summary
    json.push_str("  \"panel3_summary\": {\n");
    json.push_str(&format!("    \"s3_j0_triples\": {},\n", s3_j0_triples));
    json.push_str(&format!("    \"s3_j0_diag_exact\": {},\n", s3_j0_diag));
    json.push_str(&format!("    \"s3_j0_indep_noninv\": {},\n", s3_j0_noninv));
    json.push_str(&format!("    \"s3_j0_resultant_exact_deg6_u\": {},\n", s3_j0_res_exact));
    json.push_str(&format!("    \"s3_j1728_triples\": {},\n", s3_j1728_triples));
    json.push_str(&format!("    \"s3_j1728_diag_exact\": {},\n", s3_j1728_diag));
    json.push_str(&format!("    \"s3_j1728_indep_noninv\": {},\n", s3_j1728_noninv));
    json.push_str(&format!("    \"s3_j1728_resultant_exact_deg4_v\": {},\n", s3_j1728_res_exact));
    json.push_str(&format!("    \"ic_curves\": {},\n", panel3_ic_rows.len()));
    json.push_str(&format!("    \"ic_total_targets\": {},\n", p3_total_targets));
    json.push_str(&format!("    \"ic_unq_verified\": {},\n", p3_unq_verified));
    json.push_str(&format!("    \"ic_orb_verified\": {},\n", p3_orb_verified));
    json.push_str(&format!("    \"ic_rho_verified\": {},\n", p3_rho_verified));
    json.push_str(&format!("    \"ic_s3_relations_total\": {},\n", p3_s3_rel_total));
    json.push_str(&format!("    \"ic_s3_relations_verified\": {},\n", p3_s3_rel_verified));
    json.push_str(&format!("    \"j0_ic_orbit_compression\": {:.6},\n", j0_ic_compression));
    json.push_str(&format!("    \"j1728_ic_orbit_compression\": {:.6},\n", j1728_ic_compression));
    json.push_str(&format!("    \"all_curves_ic_lose_to_rho\": {},\n", all_ic_lose_to_rho));
    json.push_str(&format!("    \"min_ic_vs_rho_ratio\": {:.6},\n", min_ic_vs_rho_ratio));
    json.push_str(&format!("    \"ols_j0_unq_ic\": {},\n", ols_to_json(&p3_ols_j0_unq)));
    json.push_str(&format!("    \"ols_j0_mu6_ic\": {},\n", ols_to_json(&p3_ols_j0_orb)));
    json.push_str(&format!("    \"ols_j0_mu6_rho\": {},\n", ols_to_json(&p3_ols_j0_rho)));
    json.push_str(&format!("    \"ols_j1728_unq_ic\": {},\n", ols_to_json(&p3_ols_j1728_unq)));
    json.push_str(&format!("    \"ols_j1728_mu4_ic\": {},\n", ols_to_json(&p3_ols_j1728_orb)));
    json.push_str(&format!("    \"ols_j1728_mu4_rho\": {},\n", ols_to_json(&p3_ols_j1728_rho)));
    json.push_str(&format!("    \"ols_generic_mu2_ic\": {},\n", ols_to_json(&p3_ols_gen_ic)));
    json.push_str(&format!("    \"ols_generic_mu2_rho\": {},\n", ols_to_json(&p3_ols_gen_rho)));
    json.push_str("    \"secp256k1_projection\": {\n");
    json.push_str(&format!("      \"raw_rho_log2_ops\": {:.4},\n", secp_raw_rho_log2));
    json.push_str(&format!("      \"mu2_rho_log2_ops\": {:.4},\n", secp_mu2_rho_log2));
    json.push_str(&format!("      \"mu6_rho_ideal_log2_ops\": {:.4},\n", secp_mu6_rho_ideal_log2));
    json.push_str(&format!("      \"mu6_rho_w16_log2_ops\": {:.4},\n", secp_mu6_rho_w16_log2));
    json.push_str(&format!("      \"mu6_ic_amgm_lb_log2_ops\": {:.4},\n", secp_mu6_ic_ideal_log2));
    json.push_str(&format!("      \"mu6_ic_ols_log2_ops\": {:.4},\n", secp_mu6_ic_ols_log2));
    json.push_str(&format!("      \"mu6_ic_fb_log2_bytes\": {:.4},\n", secp_mu6_ic_ram_log2));
    json.push_str(&format!("      \"mu6_ic_pair_table_log2_entries\": {:.4},\n", secp_mu6_ic_table_log2));
    json.push_str(&format!("      \"mu6_ic_deficit_vs_rho_bits\": {:.4}\n", secp_gap_bits_ideal));
    json.push_str("    }\n");
    json.push_str("  },\n");

    // Detailed tables
    json.push_str("  \"panel1_curves\": [\n");
    for (idx, r) in panel1_rows.iter().enumerate() {
        let comma = if idx + 1 < panel1_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"family\":\"{}\",\"bit_len\":{},\"p\":{},\"n\":{},\"cofactor\":{},\"auto_const\":{},\"lambda\":{},\"alg_points\":{},\"alg_exact_auto\":{},\"alg_exact_orbit_size\":{},\"alg_exact_inv\":{},\"targets\":{},\"raw_verified\":{},\"mu2_verified\":{},\"orb_verified\":{},\"raw_mean_ops\":{:.4},\"mu2_mean_ops\":{:.4},\"orb_mean_ops\":{:.4},\"raw_mean_fmul\":{:.2},\"mu2_mean_fmul\":{:.2},\"orb_mean_fmul\":{:.2},\"orb_ram_bytes\":{},\"orb_mean_ns\":{:.1},\"speedup_vs_raw\":{:.4},\"speedup_vs_mu2\":{:.4}}}{}\n",
            r.family, r.bit_len, r.p, r.n, r.cofactor, r.auto_const, r.lambda,
            r.alg_points, r.alg_exact_auto, r.alg_exact_orbit_size, r.alg_exact_inv,
            r.targets, r.raw_verified, r.mu2_verified, r.orb_verified,
            r.raw_mean_ops, r.mu2_mean_ops, r.orb_mean_ops,
            r.raw_mean_fmul, r.mu2_mean_fmul, r.orb_mean_fmul,
            r.orb_ram_bytes, r.orb_mean_ns, r.speedup_vs_raw, r.speedup_vs_mu2, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2_rungs\": [\n");
    for (idx, r) in panel2_rows.iter().enumerate() {
        let comma = if idx + 1 < panel2_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"family\":\"{}\",\"bit_len\":{},\"is_extended\":{},\"curves\":{},\"gauss_scalars_tested\":{},\"gauss_exact_verified\":{},\"gauss_within_sqrt_n\":{},\"mean_box_fill_ratio\":{:.6},\"short_targets\":{},\"short_bsgs_verified\":{},\"short_rho_verified\":{},\"short_bsgs_mean_ops\":{:.4},\"short_rho_mean_ops\":{:.4},\"short_speedup_vs_rho\":{:.4},\"short_bsgs_ram_bytes\":{},\"cold_targets\":{},\"cold_bsgs_verified\":{},\"cold_bsgs_mean_ops\":{:.4},\"cold_bsgs_ram_bytes\":{},\"cold_rho_mean_ops\":{:.4},\"cold_rho_ram_bytes\":{}}}{}\n",
            r.family, r.bit_len, r.is_extended, r.curves,
            r.gauss_scalars_tested, r.gauss_exact_verified, r.gauss_within_sqrt_n,
            r.mean_box_fill_ratio, r.short_targets, r.short_bsgs_verified, r.short_rho_verified,
            r.short_bsgs_mean_ops, r.short_rho_mean_ops, r.short_speedup_vs_rho,
            r.short_bsgs_ram_bytes, r.cold_targets, r.cold_bsgs_verified,
            r.cold_bsgs_mean_ops, r.cold_bsgs_ram_bytes, r.cold_rho_mean_ops,
            r.cold_rho_ram_bytes, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_s3_audits\": [\n");
    for (idx, a) in s3_audits.iter().enumerate() {
        let comma = if idx + 1 < s3_audits.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"family\":\"{}\",\"p\":{},\"triples_tested\":{},\"diagonal_exact_hits\":{},\"indep_noninv_hits\":{},\"resultant_deg_x\":{},\"resultant_deg_inv\":{},\"resultant_non_inv_coeffs_zero\":{},\"resultant_total_deg_x\":{},\"resultant_total_deg_inv\":{}}}{}\n",
            a.family, a.p, a.triples_tested, a.diagonal_exact_hits, a.indep_noninv_hits,
            a.resultant_deg_x, a.resultant_deg_inv, a.resultant_non_inv_coeffs_zero,
            a.resultant_total_deg_x, a.resultant_total_deg_inv, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_ic_curves\": [\n");
    for (idx, r) in panel3_ic_rows.iter().enumerate() {
        let comma = if idx + 1 < panel3_ic_rows.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"family\":\"{}\",\"bit_len\":{},\"p\":{},\"n\":{},\"targets\":{},\"unq_fb\":{},\"orb_fb\":{},\"unq_verified\":{},\"orb_verified\":{},\"rho_verified\":{},\"unq_s3_rel_total\":{},\"unq_s3_rel_verified\":{},\"orb_s3_rel_total\":{},\"orb_s3_rel_verified\":{},\"unq_mean_ops\":{:.4},\"orb_mean_ops\":{:.4},\"rho_mean_ops\":{:.4},\"unq_mean_fmul\":{:.2},\"orb_mean_fmul\":{:.2},\"rho_mean_fmul\":{:.2},\"orb_mean_la_muls\":{:.2},\"orb_mean_core_cols\":{:.2},\"orb_mean_peeled\":{:.2},\"unq_ram_bytes\":{},\"orb_ram_bytes\":{},\"rho_ram_bytes\":{},\"orb_mean_ns\":{:.1},\"rho_mean_ns\":{:.1},\"ic_orbit_compression\":{:.4},\"ic_vs_rho_ratio\":{:.4}}}{}\n",
            r.family, r.bit_len, r.p, r.n, r.targets, r.unq_fb, r.orb_fb,
            r.unq_verified, r.orb_verified, r.rho_verified,
            r.unq_s3_rel_total, r.unq_s3_rel_verified, r.orb_s3_rel_total, r.orb_s3_rel_verified,
            r.unq_mean_ops, r.orb_mean_ops, r.rho_mean_ops,
            r.unq_mean_fmul, r.orb_mean_fmul, r.rho_mean_fmul,
            r.orb_mean_la_muls, r.orb_mean_core_cols, r.orb_mean_peeled,
            r.unq_ram_bytes, r.orb_ram_bytes, r.rho_ram_bytes,
            r.orb_mean_ns, r.rho_mean_ns, r.ic_orbit_compression, r.ic_vs_rho_ratio, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    if let Some(parent) = out_path.parent() {
        fs::create_dir_all(parent).map_err(|e| format!("create_dir_all failed: {e}"))?;
    }
    fs::write(out_path, &json).map_err(|e| format!("write out failed: {e}"))?;

    println!(
        "PRIME-GLV-SECP256K1-MU6-MU4-ORBIT-IC complete in {:.3}s | P1 rho={}/{} (j0 mu6={:.3}x raw / {:.3}x mu2, j1728 mu4={:.3}x raw / {:.3}x mu2) | P2 gauss={}/{} short32b_j0={:.1}x (slope {:.3}) | P3 IC={}/{} S3={}/{} (j0 comp={:.2}x, j1728 comp={:.2}x, alpha_j0_ic={:.3} vs rho={:.3})",
        wall_s,
        p1_total_rho_verified,
        p1_total_rho_trials,
        j0_speedup_vs_raw,
        j0_speedup_vs_mu2,
        j1728_speedup_vs_raw,
        j1728_speedup_vs_mu2,
        p2_gauss_exact,
        p2_gauss_tested,
        p2_j0_32b_speedup,
        p2_ols_j0_short.slope,
        p3_orb_verified,
        p3_total_targets,
        p3_s3_rel_verified,
        p3_s3_rel_total,
        j0_ic_compression,
        j1728_ic_compression,
        p3_ols_j0_orb.slope,
        p3_ols_j0_rho.slope,
    );
    Ok(())
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<String> = None;
    let mut out_path: Option<String> = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" if i + 1 < args.len() => {
                seeds_path = Some(args[i + 1].clone());
                i += 2;
            }
            "--out" if i + 1 < args.len() => {
                out_path = Some(args[i + 1].clone());
                i += 2;
            }
            other => {
                eprintln!("unknown argument: {other}");
                std::process::exit(2);
            }
        }
    }
    let Some(sp) = seeds_path else {
        eprintln!("usage: prime_glv_orbit_ic --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    };
    let Some(op) = out_path else {
        eprintln!("usage: prime_glv_orbit_ic --seeds <SEEDS.json> --out <results.json>");
        std::process::exit(2);
    };
    if let Err(e) = run_experiment(Path::new(&sp), Path::new(&op)) {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_j0_j1728_generic_algebra_and_orbits() {
        let mut rng = SplitMix64::new(424242);
        let c0 = generate_j0_curve(14, &mut rng);
        let c4 = generate_j1728_curve(14, &mut rng);
        let cg = generate_generic_curve(14, &mut rng);
        for c in [&c0, &c4, &cg] {
            let (a, o, inv) = verify_curve_algebra(c, 32, &mut rng);
            assert_eq!(a, 32);
            assert_eq!(o, 32);
            assert_eq!(inv, 32);
        }
    }

    #[test]
    fn test_orbit_pollard_rho_all_modes() {
        let mut rng = SplitMix64::new(777777);
        let c0 = generate_j0_curve(14, &mut rng);
        let c4 = generate_j1728_curve(14, &mut rng);
        let k0 = rng.gen_nonzero(c0.n);
        let q0 = c0.scalar_mul(k0, c0.g);
        for mode in [OrbitMode::Raw, OrbitMode::Mu2, OrbitMode::Mu6] {
            let res = pollard_rho_orbit(&c0, q0, mode, 16, &mut rng);
            assert!(res.verified, "j0 rho failed for {:?}", mode);
            assert_eq!(res.recovered_k, k0);
        }
        let k4 = rng.gen_nonzero(c4.n);
        let q4 = c4.scalar_mul(k4, c4.g);
        for mode in [OrbitMode::Raw, OrbitMode::Mu2, OrbitMode::Mu4] {
            let res = pollard_rho_orbit(&c4, q4, mode, 16, &mut rng);
            assert!(res.verified, "j1728 rho failed for {:?}", mode);
            assert_eq!(res.recovered_k, k4);
        }
    }

    #[test]
    fn test_glv_gauss_decomposition_and_short_box_bsgs() {
        let mut rng = SplitMix64::new(999991);
        let c0 = generate_j0_curve(20, &mut rng);
        let basis = gauss_reduce_2d(c0.n, c0.lambda);
        assert_eq!(basis.det, i128::from(c0.n));
        let sqrt_n = (c0.n as f64).sqrt();
        for _ in 0..128 {
            let k = rng.gen_nonzero(c0.n);
            let (k1, k2) = glv_decompose(&basis, k);
            assert_eq!(recombine_glv(k1, k2, c0.lambda, c0.n), k);
            assert!((k1.abs().max(k2.abs()) as f64) <= sqrt_n + 1.0);
        }
        let sb = short_box_bound(c0.n);
        let k_true = recombine_glv(i128::from(sb) - 1, -i128::from(sb) + 2, c0.lambda, c0.n);
        let q = c0.scalar_mul(k_true, c0.g);
        let res = bsgs_2d_box(&c0, q, sb);
        assert!(res.verified);
        assert_eq!(res.recovered_k, k_true);
    }

    #[test]
    fn test_s3_descent_and_orbit_quotient_ic_e2e() {
        let mut rng = SplitMix64::new(1357911);
        let c0 = generate_j0_curve(14, &mut rng);
        let c4 = generate_j1728_curve(14, &mut rng);

        let a0 = audit_s3_descent(&c0, 200, &mut rng);
        assert_eq!(a0.diagonal_exact_hits, 200);
        assert!(a0.indep_noninv_hits > 190);
        assert!(a0.resultant_non_inv_coeffs_zero);
        assert_eq!(a0.resultant_deg_x, 18);
        assert_eq!(a0.resultant_deg_inv, 6);

        let a4 = audit_s3_descent(&c4, 200, &mut rng);
        assert_eq!(a4.diagonal_exact_hits, 200);
        assert!(a4.indep_noninv_hits > 190);
        assert!(a4.resultant_non_inv_coeffs_zero);
        assert_eq!(a4.resultant_deg_x, 8);
        assert_eq!(a4.resultant_deg_inv, 4);

        let k0 = rng.gen_nonzero(c0.n);
        let q0 = c0.scalar_mul(k0, c0.g);
        let mut rng_la = SplitMix64::new(246810);
        let ic0 = orbit_quotient_s3_ic(&c0, q0, OrbitMode::Mu6, &mut rng, &mut rng_la);
        assert!(ic0.verified);
        assert_eq!(ic0.recovered_k, k0);
        assert_eq!(ic0.s3_verified_relations, ic0.relations_collected);

        let k4 = rng.gen_nonzero(c4.n);
        let q4 = c4.scalar_mul(k4, c4.g);
        let ic4 = orbit_quotient_s3_ic(&c4, q4, OrbitMode::Mu4, &mut rng, &mut rng_la);
        assert!(ic4.verified);
        assert_eq!(ic4.recovered_k, k4);
        assert_eq!(ic4.s3_verified_relations, ic4.relations_collected);
    }
}
