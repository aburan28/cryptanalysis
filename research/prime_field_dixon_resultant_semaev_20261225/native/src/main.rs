#![forbid(unsafe_code)]

mod dixon;
mod ec;
mod fp;
mod msolve;
mod semaev;

use dixon::{
    sample_bideg22_pair, solve_bideg22_dixon, solve_bideg22_exhaustive, solve_m2_dixon,
    solve_m2_exhaustive, solve_m2_mitm, solve_m3_exhaustive, solve_m3_mitm, solve_m3_raw_dixon,
    solve_m3_sym_dixon,
};
use ec::{generate_bitlength_curves, generate_prime_order_curve, pollard_rho_w16, Point};
use fp::{FpCtx, Poly, SplitMix64};
use msolve::{format_univariate_msolve, run_msolve};
use semaev::{symmetric_cubic_remainders, tri_format_msolve, S3Poly, S4Poly};
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

/// Minimal zero-dep JSON extraction helpers for SEEDS.json.
fn extract_u64_key(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key '{}' in SEEDS.json", key));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("colon after key");
    let after = rest[colon + 1..].trim_start();
    let digits: String = after.chars().take_while(|c| c.is_ascii_digit()).collect();
    digits
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("invalid u64 for key '{}'", key))
}

fn extract_u64_array(json: &str, section: &str, key: &str) -> Vec<u64> {
    let sec_needle = format!("\"{}\"", section);
    let spos = json
        .find(&sec_needle)
        .unwrap_or_else(|| panic!("missing section '{}'", section));
    let sub = &json[spos..];
    let key_needle = format!("\"{}\"", key);
    let kpos = sub
        .find(&key_needle)
        .unwrap_or_else(|| panic!("missing key '{}' in section '{}'", key, section));
    let rest = &sub[kpos + key_needle.len()..];
    let lb = rest.find('[').expect("opening '['");
    let rb = rest.find(']').expect("closing ']'");
    rest[lb + 1..rb]
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| s.parse::<u64>().expect("valid integer in array"))
        .collect()
}

fn extract_section_u64(json: &str, section: &str, key: &str) -> u64 {
    let sec_needle = format!("\"{}\"", section);
    let spos = json
        .find(&sec_needle)
        .unwrap_or_else(|| panic!("missing section '{}'", section));
    extract_u64_key(&json[spos..], key)
}

/// Ordinary least-squares log-log slope (and R^2) for (x, y) pairs with x > 0, y > 0.
fn ols_log_log_slope(points: &[(f64, f64)]) -> (f64, f64) {
    let xs: Vec<f64> = points.iter().map(|(x, _)| x.ln()).collect();
    let ys: Vec<f64> = points.iter().map(|(_, y)| y.ln()).collect();
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
    if sxx == 0.0 {
        return (0.0, 0.0);
    }
    let slope = sxy / sxx;
    let r2 = if syy == 0.0 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (slope, r2)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        if args[i] == "--seeds" && i + 1 < args.len() {
            seeds_path = args[i + 1].clone();
            i += 2;
        } else if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            i += 1;
        }
    }
    assert!(
        !seeds_path.is_empty() && !out_path.is_empty(),
        "usage: prime_dixon_semaev --seeds <SEEDS.json> --out <results.json>"
    );

    let t_total = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");

    // Load frozen seed streams
    let mut rng_pos = SplitMix64::new(extract_u64_key(&seeds_text, "panel1_bidegree_pos_control"));
    let mut rng_p1_curve = SplitMix64::new(extract_u64_key(&seeds_text, "panel1_curve_gen"));
    let mut rng_p1_fb = SplitMix64::new(extract_u64_key(&seeds_text, "panel1_fb_gen"));
    let mut rng_p1_tgt = SplitMix64::new(extract_u64_key(&seeds_text, "panel1_target_gen"));
    let mut rng_p1_cz = SplitMix64::new(extract_u64_key(&seeds_text, "panel1_cz_rng"));

    let mut rng_p2_curve = SplitMix64::new(extract_u64_key(&seeds_text, "panel2_curve_gen"));
    let mut rng_p2_fb = SplitMix64::new(extract_u64_key(&seeds_text, "panel2_fb_gen"));
    let mut rng_p2_tgt = SplitMix64::new(extract_u64_key(&seeds_text, "panel2_target_gen"));
    let mut rng_p2_cz = SplitMix64::new(extract_u64_key(&seeds_text, "panel2_cz_rng"));

    let mut rng_rho_curve = SplitMix64::new(extract_u64_key(&seeds_text, "panel2_rho_curve_gen"));
    let mut rng_rho_tgt = SplitMix64::new(extract_u64_key(&seeds_text, "panel2_rho_targets"));
    let mut rng_rho_walk = SplitMix64::new(extract_u64_key(&seeds_text, "panel2_rho_walks"));

    let pos_primes = extract_u64_array(&seeds_text, "panel1_pos_control", "primes");
    let pos_insts = extract_section_u64(&seeds_text, "panel1_pos_control", "instances_per_prime") as usize;

    let m2_primes = extract_u64_array(&seeds_text, "panel1_m2_semaev", "primes");
    let m2_sizes: Vec<usize> = extract_u64_array(&seeds_text, "panel1_m2_semaev", "factor_base_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let m2_targets = extract_section_u64(&seeds_text, "panel1_m2_semaev", "targets_per_cell") as usize;

    let m3_primes = extract_u64_array(&seeds_text, "panel2_m3_semaev", "primes");
    let m3_sizes: Vec<usize> = extract_u64_array(&seeds_text, "panel2_m3_semaev", "factor_base_sizes")
        .into_iter()
        .map(|v| v as usize)
        .collect();
    let m3_targets = extract_section_u64(&seeds_text, "panel2_m3_semaev", "targets_per_cell") as usize;

    let rho_bits: Vec<u32> = extract_u64_array(&seeds_text, "panel2_pollard_rho", "bit_lengths")
        .into_iter()
        .map(|v| v as u32)
        .collect();
    let rho_curves_per_bit = extract_section_u64(&seeds_text, "panel2_pollard_rho", "curves_per_bit") as usize;
    let rho_targets_per_curve = extract_section_u64(&seeds_text, "panel2_pollard_rho", "targets_per_curve") as usize;
    let rho_walk_width = extract_section_u64(&seeds_text, "panel2_pollard_rho", "walk_width") as usize;

    // ========================================================================
    // PANEL 1A: Positive Control — Bidegree-(2, 2) Curve Intersection
    // ========================================================================
    let mut pos_rows_json = Vec::new();
    let mut pos_all_parity = true;
    let mut pos_all_det_eq = true;
    let mut pos_speedups = Vec::new();
    let mut pos_total_roots = 0usize;

    for &p in &pos_primes {
        for inst_idx in 0..pos_insts {
            let planted: Vec<(u64, u64)> = if inst_idx == 0 {
                let x0 = 1 + rng_pos.gen_range(p - 1);
                let y0 = 1 + rng_pos.gen_range(p - 1);
                let mut x1 = 1 + rng_pos.gen_range(p - 1);
                if x1 == x0 {
                    x1 = (x0 % (p - 1)) + 1;
                }
                let y1 = 1 + rng_pos.gen_range(p - 1);
                vec![(x0, y0), (x1, y1)]
            } else {
                Vec::new()
            };
            let (g1, g2) = sample_bideg22_pair(p, &planted, &mut rng_pos);

            let t0 = Instant::now();
            let dres = solve_bideg22_dixon(&g1, &g2, p, &mut rng_p1_cz);
            let dixon_ms = t0.elapsed().as_secs_f64() * 1000.0;

            let exh = solve_bideg22_exhaustive(&g1, &g2, p);

            let ms = run_msolve(
                &["y", "x"],
                p,
                &[g1.format_msolve("x", "y"), g2.format_msolve("x", "y")],
                &mut rng_p1_cz,
            );
            let mut ms_roots: Vec<(u64, u64)> =
                ms.solutions.iter().map(|v| (v[1], v[0])).collect();
            ms_roots.sort_unstable();
            ms_roots.dedup();

            let parity_ok = dres.roots == exh && ms_roots == exh;
            let det_ok = dres.bezout_eq_sylvester && dres.pencil_eq_sylvester;
            pos_all_parity &= parity_ok;
            pos_all_det_eq &= det_ok;
            pos_total_roots += exh.len();
            let speedup = ms.wall_ms / dixon_ms.max(1e-6);
            pos_speedups.push(speedup);

            pos_rows_json.push(format!(
                concat!(
                    "    {{\"p\": {}, \"instance\": {}, \"planted\": {}, \"n_roots\": {}, ",
                    "\"bezout_dim\": {}, \"sylvester_dim\": {}, \"pencil_dim\": {}, ",
                    "\"resultant_deg\": {}, \"bezout_eq_sylvester\": {}, \"pencil_eq_sylvester\": {}, ",
                    "\"fmuls_bezout\": {}, \"fmuls_sylvester\": {}, \"fmuls_pencil\": {}, ",
                    "\"dixon_wall_ms\": {:.4}, \"msolve_max_rows\": {}, \"msolve_max_cols\": {}, ",
                    "\"msolve_peak_cells\": {}, \"msolve_wall_ms\": {:.3}, ",
                    "\"wall_speedup_vs_msolve\": {:.1}, \"exact_parity\": {}}}"
                ),
                p,
                inst_idx,
                if inst_idx == 0 { "true" } else { "false" },
                exh.len(),
                dres.bezout_dim,
                dres.sylvester_dim,
                dres.pencil_dim,
                dres.resultant_deg,
                dres.bezout_eq_sylvester,
                dres.pencil_eq_sylvester,
                dres.fmuls_bezout,
                dres.fmuls_sylvester,
                dres.fmuls_pencil,
                dixon_ms,
                ms.max_mat_rows,
                ms.max_mat_cols,
                ms.peak_cells,
                ms.wall_ms,
                speedup,
                parity_ok
            ));
        }
    }
    assert!(pos_all_parity, "Panel 1A bidegree-(2,2) root parity failure");
    assert!(pos_all_det_eq, "Panel 1A determinant identity failure");

    // ========================================================================
    // PANEL 1B: Prime-Field m = 2 Semaev (S_3 + f_B)
    // ========================================================================
    let mut m2_rows_json = Vec::new();
    let mut m2_all_parity = true;
    let mut m2_all_ident = true;
    let mut m2_dixon_fmul_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m2_mitm_fmul_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m2_dixon_ms_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m2_msolve_cells_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m2_msolve_ms_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m2_total_sols = 0usize;

    for &p in &m2_primes {
        let curve = generate_prime_order_curve(p, &mut rng_p1_curve);
        let mut ctx = FpCtx::new(p);
        for &bsize in &m2_sizes {
            let fb_pts = curve.sample_factor_base(bsize, &mut rng_p1_fb);
            let fb_xs: Vec<u64> = fb_pts
                .iter()
                .map(|pt| match pt {
                    Point::Affine(x, _) => *x,
                    Point::Inf => unreachable!(),
                })
                .collect();
            let f_b = Poly::from_roots(&fb_xs, &mut ctx);
            let f1_str = format_univariate_msolve(&f_b, "x1");
            let f2_str = format_univariate_msolve(&f_b, "x2");

            for t_idx in 0..m2_targets {
                let target_q = if t_idx == 0 {
                    // Planted decomposable Q = P_0 + P_1
                    curve.add(fb_pts[0], fb_pts[1], &mut ctx)
                } else {
                    let k = 2 + rng_p1_tgt.gen_range(curve.order - 3);
                    curve.mul(curve.gen, k, &mut ctx)
                };
                let Point::Affine(x_q, _) = target_q else {
                    unreachable!("non-infinity target")
                };
                let s3 = S3Poly::build(curve.a, curve.b, x_q, &mut ctx);

                let t_d = Instant::now();
                let dres = solve_m2_dixon(&s3, &fb_xs, p, &mut rng_p1_cz);
                let dixon_ms = t_d.elapsed().as_secs_f64() * 1000.0;

                let t_m = Instant::now();
                let (mitm_sols, mitm_fmuls) = solve_m2_mitm(&s3, &fb_xs, p);
                let mitm_ms = t_m.elapsed().as_secs_f64() * 1000.0;

                let (exh_sols, exh_fmuls) = solve_m2_exhaustive(&s3, &fb_xs, p);

                let ms = run_msolve(
                    &["x2", "x1"],
                    p,
                    &[s3.format_msolve("x1", "x2"), f1_str.clone(), f2_str.clone()],
                    &mut rng_p1_cz,
                );
                let mut ms_sols: Vec<(u64, u64)> =
                    ms.solutions.iter().map(|v| (v[1], v[0])).collect();
                ms_sols.sort_unstable();
                ms_sols.dedup();

                let parity_ok =
                    dres.solutions == exh_sols && mitm_sols == exh_sols && ms_sols == exh_sols;
                let ident_ok = dres.pencil_identity_ok
                    && dres.sylvester_identity_ok
                    && dres.dixon_dim == bsize
                    && dres.resultant_deg <= 2 * bsize;
                m2_all_parity &= parity_ok;
                m2_all_ident &= ident_ok;
                m2_total_sols += exh_sols.len();

                m2_dixon_fmul_by_b.entry(bsize).or_default().push(dres.fmuls as f64);
                m2_mitm_fmul_by_b.entry(bsize).or_default().push(mitm_fmuls as f64);
                m2_dixon_ms_by_b.entry(bsize).or_default().push(dixon_ms);
                m2_msolve_cells_by_b.entry(bsize).or_default().push(ms.peak_cells as f64);
                m2_msolve_ms_by_b.entry(bsize).or_default().push(ms.wall_ms);

                m2_rows_json.push(format!(
                    concat!(
                        "    {{\"p\": {}, \"curve_order\": {}, \"B\": {}, \"target_idx\": {}, ",
                        "\"planted\": {}, \"n_solutions\": {}, \"dixon_dim\": {}, \"sylvester_dim\": {}, ",
                        "\"pencil_dim\": {}, \"resultant_deg\": {}, \"dixon_fmuls\": {}, ",
                        "\"mitm_fmuls\": {}, \"exh_fmuls\": {}, \"dixon_wall_ms\": {:.4}, ",
                        "\"mitm_wall_ms\": {:.4}, \"msolve_max_rows\": {}, \"msolve_max_cols\": {}, ",
                        "\"msolve_peak_cells\": {}, \"msolve_wall_ms\": {:.3}, ",
                        "\"pencil_identity_ok\": {}, \"sylvester_identity_ok\": {}, \"exact_parity\": {}}}"
                    ),
                    p,
                    curve.order,
                    bsize,
                    t_idx,
                    if t_idx == 0 { "true" } else { "false" },
                    exh_sols.len(),
                    dres.dixon_dim,
                    dres.sylvester_dim,
                    dres.pencil_dim,
                    dres.resultant_deg,
                    dres.fmuls,
                    mitm_fmuls,
                    exh_fmuls,
                    dixon_ms,
                    mitm_ms,
                    ms.max_mat_rows,
                    ms.max_mat_cols,
                    ms.peak_cells,
                    ms.wall_ms,
                    dres.pencil_identity_ok,
                    dres.sylvester_identity_ok,
                    parity_ok
                ));
            }
        }
    }
    assert!(m2_all_parity, "Panel 1B m=2 exact solution parity failure");
    assert!(m2_all_ident, "Panel 1B m=2 pencil/sylvester identity failure");

    let mean_vec = |v: &[f64]| v.iter().sum::<f64>() / (v.len() as f64);
    let m2_dixon_pts: Vec<(f64, f64)> = m2_sizes
        .iter()
        .map(|&b| (b as f64, mean_vec(&m2_dixon_fmul_by_b[&b])))
        .collect();
    let m2_mitm_pts: Vec<(f64, f64)> = m2_sizes
        .iter()
        .map(|&b| (b as f64, mean_vec(&m2_mitm_fmul_by_b[&b])))
        .collect();
    let (m2_dixon_slope, m2_dixon_r2) = ols_log_log_slope(&m2_dixon_pts);
    let (m2_mitm_slope, m2_mitm_r2) = ols_log_log_slope(&m2_mitm_pts);

    // ========================================================================
    // PANEL 2A: Prime-Field m = 3 Semaev (S_4 + f_B), Raw & Symmetric Dixon
    // ========================================================================
    let mut m3_rows_json = Vec::new();
    let mut m3_all_raw_parity = true;
    let mut m3_all_sym_parity = true;
    let mut m3_all_quot_ok = true;
    let mut m3_raw_fmul_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m3_sym_fmul_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m3_mitm_fmul_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m3_raw_ms_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m3_sym_ms_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m3_msolve_raw_cells_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
    let mut m3_msolve_sym_cells_by_b: BTreeMap<usize, Vec<f64>> = BTreeMap::new();

    for &p in &m3_primes {
        let curve = generate_prime_order_curve(p, &mut rng_p2_curve);
        let mut ctx = FpCtx::new(p);
        for &bsize in &m3_sizes {
            let fb_pts = curve.sample_factor_base(bsize, &mut rng_p2_fb);
            let fb_xs: Vec<u64> = fb_pts
                .iter()
                .map(|pt| match pt {
                    Point::Affine(x, _) => *x,
                    Point::Inf => unreachable!(),
                })
                .collect();
            let f_b = Poly::from_roots(&fb_xs, &mut ctx);
            let f1_str = format_univariate_msolve(&f_b, "x1");
            let f2_str = format_univariate_msolve(&f_b, "x2");
            let f3_str = format_univariate_msolve(&f_b, "x3");
            let [r0, r1, r2] = symmetric_cubic_remainders(&f_b.coeffs, &mut ctx);
            let r0_str = tri_format_msolve(&r0, "e1", "e2", "e3");
            let r1_str = tri_format_msolve(&r1, "e1", "e2", "e3");
            let r2_str = tri_format_msolve(&r2, "e1", "e2", "e3");

            for t_idx in 0..m3_targets {
                let target_q = if t_idx == 0 {
                    // Planted distinct decomposable Q = P_0 + P_1 + P_2
                    let p01 = curve.add(fb_pts[0], fb_pts[1], &mut ctx);
                    curve.add(p01, fb_pts[2], &mut ctx)
                } else {
                    let k = 3 + rng_p2_tgt.gen_range(curve.order - 4);
                    curve.mul(curve.gen, k, &mut ctx)
                };
                let Point::Affine(x_q, _) = target_q else {
                    unreachable!("non-infinity target")
                };
                let s4 = S4Poly::build(curve.a, curve.b, x_q, &mut ctx);
                let s4_sym = s4.to_symmetric_tripoly(&mut ctx);

                // 1. Raw trivariate Dixon
                let t_raw = Instant::now();
                let raw_res = solve_m3_raw_dixon(&s4, &fb_xs, p, &mut rng_p2_cz);
                let raw_ms = t_raw.elapsed().as_secs_f64() * 1000.0;

                // 2. Symmetric (e_1, e_2, e_3) trivariate Dixon
                let t_sym = Instant::now();
                let sym_res = solve_m3_sym_dixon(&s4_sym, &fb_xs, p, &mut rng_p2_cz);
                let sym_ms = t_sym.elapsed().as_secs_f64() * 1000.0;

                // 3. Direct O(|B|^2) pair-table MITM
                let t_mitm = Instant::now();
                let (mitm_sols, mitm_fmuls) =
                    solve_m3_mitm(curve.a, curve.b, x_q, &s4, &fb_xs, p);
                let mitm_ms = t_mitm.elapsed().as_secs_f64() * 1000.0;

                // 4. Exhaustive B^3 oracle
                let exh = solve_m3_exhaustive(&s4, &fb_xs, p);
                let exh_ord = exh.ordered;
                let exh_dist = exh.distinct_triples;
                let exh_fmuls = exh.fmuls;

                // 5. msolve 0.11.0 F4 (raw)
                let s4_str = tri_format_msolve(&s4.to_tripoly(), "x1", "x2", "x3");
                let ms_raw = run_msolve(
                    &["x3", "x2", "x1"],
                    p,
                    &[s4_str, f1_str.clone(), f2_str.clone(), f3_str.clone()],
                    &mut rng_p2_cz,
                );
                let mut ms_raw_sols: Vec<(u64, u64, u64)> = ms_raw
                    .solutions
                    .iter()
                    .map(|v| (v[2], v[1], v[0]))
                    .collect();
                ms_raw_sols.sort_unstable();
                ms_raw_sols.dedup();

                // 6. msolve 0.11.0 F4 (symmetric)
                let s4_sym_str = tri_format_msolve(&s4_sym, "e1", "e2", "e3");
                let ms_sym = run_msolve(
                    &["e3", "e2", "e1"],
                    p,
                    &[s4_sym_str, r0_str.clone(), r1_str.clone(), r2_str.clone()],
                    &mut rng_p2_cz,
                );
                let mut ms_sym_triples = Vec::new();
                for sol in &ms_sym.solutions {
                    let (e3, e2, e1) = (sol[0], sol[1], sol[2]);
                    let cubic = Poly::from_coeffs(vec![ctx.neg(e3), e2, ctx.neg(e1), 1], p);
                    let rts = cubic.find_all_fp_roots(&mut ctx, &mut rng_p2_cz);
                    if rts.len() == 3 {
                        ms_sym_triples.push([rts[0], rts[1], rts[2]]);
                    }
                }
                ms_sym_triples.sort_unstable();
                ms_sym_triples.dedup();

                let raw_parity = raw_res.solutions == exh_ord
                    && mitm_sols == exh_ord
                    && ms_raw_sols == exh_ord;
                let sym_parity =
                    sym_res.distinct_triples == exh_dist && ms_sym_triples == exh_dist;

                m3_all_raw_parity &= raw_parity;
                m3_all_sym_parity &= sym_parity;
                m3_all_quot_ok &= raw_res.quotient_identity_ok;

                m3_raw_fmul_by_b.entry(bsize).or_default().push(raw_res.fmuls as f64);
                m3_sym_fmul_by_b.entry(bsize).or_default().push(sym_res.fmuls as f64);
                m3_mitm_fmul_by_b.entry(bsize).or_default().push(mitm_fmuls as f64);
                m3_raw_ms_by_b.entry(bsize).or_default().push(raw_ms);
                m3_sym_ms_by_b.entry(bsize).or_default().push(sym_ms);
                m3_msolve_raw_cells_by_b
                    .entry(bsize)
                    .or_default()
                    .push(ms_raw.peak_cells as f64);
                m3_msolve_sym_cells_by_b
                    .entry(bsize)
                    .or_default()
                    .push(ms_sym.peak_cells as f64);

                m3_rows_json.push(format!(
                    concat!(
                        "    {{\"p\": {}, \"curve_order\": {}, \"B\": {}, \"target_idx\": {}, ",
                        "\"planted\": {}, \"n_ordered\": {}, \"n_distinct_triples\": {}, ",
                        "\"raw_dixon_dim\": {}, \"raw_dixon_rank\": {}, \"raw_ext_dim\": {}, ",
                        "\"raw_ext_deg\": {}, \"raw_quotient_deg\": {}, \"raw_quotient_ok\": {}, ",
                        "\"raw_dixon_fmuls\": {}, \"raw_dixon_wall_ms\": {:.3}, ",
                        "\"sym_dixon_rows\": {}, \"sym_dixon_cols\": {}, \"sym_dixon_rank\": {}, ",
                        "\"sym_minor_deg\": {}, \"sym_minor_deg_bound\": {}, \"sym_e1_candidates\": {}, ",
                        "\"sym_dixon_fmuls\": {}, \"sym_dixon_wall_ms\": {:.3}, ",
                        "\"mitm_fmuls\": {}, \"mitm_wall_ms\": {:.4}, \"exh_fmuls\": {}, ",
                        "\"msolve_raw_rows\": {}, \"msolve_raw_cols\": {}, \"msolve_raw_peak_cells\": {}, ",
                        "\"msolve_raw_rounds\": {}, \"msolve_raw_wall_ms\": {:.3}, \"msolve_raw_cpu_s\": {:.3}, ",
                        "\"msolve_sym_rows\": {}, \"msolve_sym_cols\": {}, \"msolve_sym_peak_cells\": {}, ",
                        "\"msolve_sym_rounds\": {}, \"msolve_sym_wall_ms\": {:.3}, \"msolve_sym_cpu_s\": {:.3}, ",
                        "\"raw_parity\": {}, \"sym_parity\": {}}}"
                    ),
                    p,
                    curve.order,
                    bsize,
                    t_idx,
                    if t_idx == 0 { "true" } else { "false" },
                    exh_ord.len(),
                    exh_dist.len(),
                    raw_res.dim,
                    raw_res.rank,
                    raw_res.ext_block_dim,
                    raw_res.ext_deg,
                    raw_res.quotient_deg,
                    raw_res.quotient_identity_ok,
                    raw_res.fmuls,
                    raw_ms,
                    sym_res.rows,
                    sym_res.cols,
                    sym_res.generic_rank,
                    sym_res.minor_deg,
                    sym_res.minor_deg_bound,
                    sym_res.e1_candidates,
                    sym_res.fmuls,
                    sym_ms,
                    mitm_fmuls,
                    mitm_ms,
                    exh_fmuls,
                    ms_raw.max_mat_rows,
                    ms_raw.max_mat_cols,
                    ms_raw.peak_cells,
                    ms_raw.f4_rounds,
                    ms_raw.wall_ms,
                    ms_raw.msolve_cpu_s,
                    ms_sym.max_mat_rows,
                    ms_sym.max_mat_cols,
                    ms_sym.peak_cells,
                    ms_sym.f4_rounds,
                    ms_sym.wall_ms,
                    ms_sym.msolve_cpu_s,
                    raw_parity,
                    sym_parity
                ));
            }
        }
    }
    assert!(m3_all_raw_parity, "Panel 2 m=3 raw parity failure");
    assert!(m3_all_sym_parity, "Panel 2 m=3 symmetric parity failure");
    assert!(m3_all_quot_ok, "Panel 2 m=3 quotient identity failure");

    let m3_raw_pts: Vec<(f64, f64)> = m3_sizes
        .iter()
        .map(|&b| (b as f64, mean_vec(&m3_raw_fmul_by_b[&b])))
        .collect();
    let m3_sym_pts: Vec<(f64, f64)> = m3_sizes
        .iter()
        .map(|&b| (b as f64, mean_vec(&m3_sym_fmul_by_b[&b])))
        .collect();
    let m3_mitm_pts: Vec<(f64, f64)> = m3_sizes
        .iter()
        .map(|&b| (b as f64, mean_vec(&m3_mitm_fmul_by_b[&b])))
        .collect();
    let (m3_raw_slope, m3_raw_r2) = ols_log_log_slope(&m3_raw_pts);
    let (m3_sym_slope, m3_sym_r2) = ols_log_log_slope(&m3_sym_pts);
    let (m3_mitm_slope, m3_mitm_r2) = ols_log_log_slope(&m3_mitm_pts);

    // ========================================================================
    // PANEL 2B: Matched W = 16 Cycle-Free Pollard Rho (12..18b) vs E2E Dixon
    // ========================================================================
    let mut rho_bits_json = Vec::new();
    let mut total_rho_solves = 0usize;
    let mut total_rho_verified = 0usize;
    let mut total_rho_restarts = 0u64;
    let mut all_s_rho = Vec::new();

    for &bits in &rho_bits {
        let curves = generate_bitlength_curves(bits, rho_curves_per_bit, &mut rng_rho_curve);
        let mut s_vals = Vec::new();
        let mut ops_vals = Vec::new();
        let mut mean_n = 0.0f64;
        let mut verified_b = 0usize;

        for curve in &curves {
            mean_n += curve.order as f64;
            let mut ctx = FpCtx::new(curve.p);
            for _ in 0..rho_targets_per_curve {
                let k_true = 2 + rng_rho_tgt.gen_range(curve.order - 3);
                let q_pt = curve.mul(curve.gen, k_true, &mut ctx);
                let res = pollard_rho_w16(curve, q_pt, rho_walk_width, &mut rng_rho_walk);
                total_rho_solves += 1;
                total_rho_restarts += res.restarts as u64;
                assert!(
                    res.verified && res.recovered_k == k_true,
                    "Pollard rho verification failed at {}b (p={})",
                    bits,
                    curve.p
                );
                total_rho_verified += 1;
                verified_b += 1;
                let s = (res.group_ops as f64) / (curve.order as f64).sqrt();
                s_vals.push(s);
                all_s_rho.push(s);
                ops_vals.push(res.group_ops as f64);
            }
        }
        mean_n /= curves.len() as f64;
        let mean_s_rho = mean_vec(&s_vals);
        let mean_ops = mean_vec(&ops_vals);

        // Exact theoretical E2E relation-collection cost models (normalized by sqrt(N), omega=3):
        // At optimal delta -> 0^+ (smallest valid B = N^(1/3) for m=2 or N^(1/4) for m=3):
        // Full collection of |B| relations:
        //   E2E_Dixon_m2(B) = max(B, N / B) * (2 B + 1) * (B^3 / 3)   [omega = 3]
        //   E2E_Dixon_m3(B) = max(B, 6 N / B^2) * (4 B^2 + 1) * ((B^2 + 16)^3 / 3)
        //   E2E_MITM_m2(B)  = max(B, N / B) * B = max(B^2, N)  [>= N]
        //   E2E_MITM_m3(B)  = max(B, 6 N / B^2) * B^2 = max(B^3, 6 N)
        let b_opt_m2 = mean_n.powf(0.25).max(4.0);
        let e2e_dixon_m2_s =
            (mean_n / b_opt_m2).max(b_opt_m2) * (2.0 * b_opt_m2 + 1.0) * (b_opt_m2.powi(3) / 3.0)
                / mean_n.sqrt();
        let b_opt_m3 = mean_n.powf(1.0 / 6.0).max(4.0);
        let dim3 = b_opt_m3 * b_opt_m3 + 16.0;
        let e2e_dixon_m3_s =
            (6.0 * mean_n / (b_opt_m3 * b_opt_m3)).max(b_opt_m3) * (4.0 * b_opt_m3 * b_opt_m3 + 1.0) * (dim3.powi(3) / 3.0)
                / mean_n.sqrt();
        let e2e_mitm_m2_s = mean_n.sqrt(); // N / sqrt(N) = sqrt(N)

        rho_bits_json.push(format!(
            concat!(
                "    {{\"bits\": {}, \"curves\": {}, \"solves\": {}, \"verified\": {}, ",
                "\"mean_N\": {:.1}, \"mean_group_ops\": {:.1}, \"mean_s_rho\": {:.4}, ",
                "\"e2e_mitm_m2_s\": {:.2}, \"e2e_dixon_m2_s\": {:.2}, \"e2e_dixon_m3_s\": {:.2}}}"
            ),
            bits,
            curves.len(),
            s_vals.len(),
            verified_b,
            mean_n,
            mean_ops,
            mean_s_rho,
            e2e_mitm_m2_s,
            e2e_dixon_m2_s,
            e2e_dixon_m3_s
        ));
    }

    let total_wall_s = t_total.elapsed().as_secs_f64();
    let mean_pos_speedup = mean_vec(&pos_speedups);
    let min_pos_speedup = pos_speedups.iter().copied().fold(f64::INFINITY, f64::min);
    let mean_s_rho_all = mean_vec(&all_s_rho);
    let m2_ratio_b16 = mean_vec(&m2_dixon_fmul_by_b[&16]) / mean_vec(&m2_mitm_fmul_by_b[&16]);
    let m3_raw_ratio_b8 = mean_vec(&m3_raw_fmul_by_b[&8]) / mean_vec(&m3_mitm_fmul_by_b[&8]);
    let m3_sym_ratio_b8 = mean_vec(&m3_sym_fmul_by_b[&8]) / mean_vec(&m3_mitm_fmul_by_b[&8]);
    let m3_cell_compression_b8 =
        mean_vec(&m3_msolve_raw_cells_by_b[&8]) / (16.0 * 18.0);

    // Emit clean JSON
    let json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-DIXON-RESULTANT-SEMAEV-20261225\",\n",
            "  \"total_wall_s\": {:.4},\n",
            "  \"panel1_pos_summary\": {{\n",
            "    \"instances\": {},\n",
            "    \"total_roots_found\": {},\n",
            "    \"all_exact_parity\": {},\n",
            "    \"all_det_identities_ok\": {},\n",
            "    \"bezout_dim\": 2,\n",
            "    \"sylvester_dim\": 4,\n",
            "    \"pencil_dim\": 8,\n",
            "    \"mean_wall_speedup_vs_msolve\": {:.1},\n",
            "    \"min_wall_speedup_vs_msolve\": {:.1}\n",
            "  }},\n",
            "  \"panel1_m2_summary\": {{\n",
            "    \"instances\": {},\n",
            "    \"total_solutions\": {},\n",
            "    \"all_exact_parity\": {},\n",
            "    \"all_identities_ok\": {},\n",
            "    \"dixon_fmul_ols_slope\": {:.4},\n",
            "    \"dixon_fmul_ols_r2\": {:.4},\n",
            "    \"mitm_fmul_ols_slope\": {:.4},\n",
            "    \"mitm_fmul_ols_r2\": {:.4},\n",
            "    \"b16_dixon_over_mitm_fmul_ratio\": {:.2},\n",
            "    \"b16_mean_dixon_fmuls\": {:.1},\n",
            "    \"b16_mean_mitm_fmuls\": {:.1},\n",
            "    \"b16_mean_dixon_wall_ms\": {:.4},\n",
            "    \"b16_mean_msolve_wall_ms\": {:.3},\n",
            "    \"b16_mean_msolve_peak_cells\": {:.1}\n",
            "  }},\n",
            "  \"panel2_m3_summary\": {{\n",
            "    \"instances\": {},\n",
            "    \"all_raw_parity\": {},\n",
            "    \"all_sym_parity\": {},\n",
            "    \"all_quotient_identities_ok\": {},\n",
            "    \"raw_dixon_fmul_ols_slope\": {:.4},\n",
            "    \"raw_dixon_fmul_ols_r2\": {:.4},\n",
            "    \"sym_dixon_fmul_ols_slope\": {:.4},\n",
            "    \"sym_dixon_fmul_ols_r2\": {:.4},\n",
            "    \"mitm_fmul_ols_slope\": {:.4},\n",
            "    \"mitm_fmul_ols_r2\": {:.4},\n",
            "    \"b8_raw_dixon_over_mitm_fmul_ratio\": {:.2},\n",
            "    \"b8_sym_dixon_over_mitm_fmul_ratio\": {:.2},\n",
            "    \"b8_mean_raw_dixon_fmuls\": {:.1},\n",
            "    \"b8_mean_sym_dixon_fmuls\": {:.1},\n",
            "    \"b8_mean_mitm_fmuls\": {:.1},\n",
            "    \"b8_mean_raw_dixon_wall_ms\": {:.3},\n",
            "    \"b8_mean_sym_dixon_wall_ms\": {:.3},\n",
            "    \"b8_mean_msolve_raw_peak_cells\": {:.1},\n",
            "    \"b8_mean_msolve_sym_peak_cells\": {:.1},\n",
            "    \"b8_sym_cell_compression_vs_raw_msolve\": {:.1}\n",
            "  }},\n",
            "  \"panel2_rho_summary\": {{\n",
            "    \"total_solves\": {},\n",
            "    \"total_verified\": {},\n",
            "    \"total_restarts\": {},\n",
            "    \"walk_width\": {},\n",
            "    \"overall_mean_s_rho\": {:.4}\n",
            "  }},\n",
            "  \"panel1_pos_rows\": [\n{}\n  ],\n",
            "  \"panel1_m2_rows\": [\n{}\n  ],\n",
            "  \"panel2_m3_rows\": [\n{}\n  ],\n",
            "  \"panel2_rho_by_bits\": [\n{}\n  ]\n",
            "}}\n"
        ),
        total_wall_s,
        pos_rows_json.len(),
        pos_total_roots,
        pos_all_parity,
        pos_all_det_eq,
        mean_pos_speedup,
        min_pos_speedup,
        m2_rows_json.len(),
        m2_total_sols,
        m2_all_parity,
        m2_all_ident,
        m2_dixon_slope,
        m2_dixon_r2,
        m2_mitm_slope,
        m2_mitm_r2,
        m2_ratio_b16,
        mean_vec(&m2_dixon_fmul_by_b[&16]),
        mean_vec(&m2_mitm_fmul_by_b[&16]),
        mean_vec(&m2_dixon_ms_by_b[&16]),
        mean_vec(&m2_msolve_ms_by_b[&16]),
        mean_vec(&m2_msolve_cells_by_b[&16]),
        m3_rows_json.len(),
        m3_all_raw_parity,
        m3_all_sym_parity,
        m3_all_quot_ok,
        m3_raw_slope,
        m3_raw_r2,
        m3_sym_slope,
        m3_sym_r2,
        m3_mitm_slope,
        m3_mitm_r2,
        m3_raw_ratio_b8,
        m3_sym_ratio_b8,
        mean_vec(&m3_raw_fmul_by_b[&8]),
        mean_vec(&m3_sym_fmul_by_b[&8]),
        mean_vec(&m3_mitm_fmul_by_b[&8]),
        mean_vec(&m3_raw_ms_by_b[&8]),
        mean_vec(&m3_sym_ms_by_b[&8]),
        mean_vec(&m3_msolve_raw_cells_by_b[&8]),
        mean_vec(&m3_msolve_sym_cells_by_b[&8]),
        m3_cell_compression_b8,
        total_rho_solves,
        total_rho_verified,
        total_rho_restarts,
        rho_walk_width,
        mean_s_rho_all,
        pos_rows_json.join(",\n"),
        m2_rows_json.join(",\n"),
        m3_rows_json.join(",\n"),
        rho_bits_json.join(",\n"),
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output directory");
    }
    fs::write(&out_path, json).expect("write results.json");
    println!(
        "Wave 55A complete in {:.2}s | PosCtrl: {}/{} (speedup {:.1}x) | m=2: {}/{} (slope {:.2} vs MITM {:.2}) | m=3: {}/{} (raw slope {:.2}, sym slope {:.2}, MITM {:.2}) | Rho: {}/{} (S_rho={:.3})",
        total_wall_s,
        pos_rows_json.len(),
        pos_rows_json.len(),
        mean_pos_speedup,
        m2_rows_json.len(),
        m2_rows_json.len(),
        m2_dixon_slope,
        m2_mitm_slope,
        m3_rows_json.len(),
        m3_rows_json.len(),
        m3_raw_slope,
        m3_sym_slope,
        m3_mitm_slope,
        total_rho_verified,
        total_rho_solves,
        mean_s_rho_all
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_fp_sqrt_and_cantor_zassenhaus() {
        for &p in &[307u64, 1009, 4099, 16381] {
            let mut ctx = FpCtx::new(p);
            let mut rng = SplitMix64::new(42 + p);
            let roots = vec![3, 17, 45, 99, 150, 211];
            let poly = Poly::from_roots(&roots, &mut ctx);
            let found = poly.find_all_fp_roots(&mut ctx, &mut rng);
            assert_eq!(found, roots);
            // Multiply by an irreducible quadratic x^2 + non_qr
            let mut non_qr = 2u64;
            while ctx.is_qr(non_qr) {
                non_qr += 1;
            }
            let irred = Poly::from_coeffs(vec![ctx.neg(non_qr), 0, 1], p);
            let prod = poly.mul(&irred, &mut ctx);
            let found2 = prod.find_all_fp_roots(&mut ctx, &mut rng);
            assert_eq!(found2, roots);
        }
    }

    #[test]
    fn test_bideg22_bezout_sylvester_pencil_parity() {
        let p = 307u64;
        let mut rng = SplitMix64::new(12345);
        let (g1, g2) = sample_bideg22_pair(p, &[(11, 29), (47, 83)], &mut rng);
        let dres = solve_bideg22_dixon(&g1, &g2, p, &mut rng);
        let exh = solve_bideg22_exhaustive(&g1, &g2, p);
        assert!(dres.bezout_eq_sylvester);
        assert!(dres.pencil_eq_sylvester);
        assert_eq!(dres.roots, exh);
        assert!(dres.roots.contains(&(11, 29)));
        assert!(dres.roots.contains(&(47, 83)));
    }

    #[test]
    fn test_m2_dixon_vs_mitm_vs_exhaustive() {
        let p = 307u64;
        let mut rng = SplitMix64::new(777);
        let curve = generate_prime_order_curve(p, &mut rng);
        let mut ctx = FpCtx::new(p);
        let fb_pts = curve.sample_factor_base(8, &mut rng);
        let fb_xs: Vec<u64> = fb_pts
            .iter()
            .map(|pt| match pt {
                Point::Affine(x, _) => *x,
                Point::Inf => unreachable!(),
            })
            .collect();
        let q_pt = curve.add(fb_pts[0], fb_pts[3], &mut ctx);
        let Point::Affine(x_q, _) = q_pt else { unreachable!() };
        let s3 = S3Poly::build(curve.a, curve.b, x_q, &mut ctx);
        let dres = solve_m2_dixon(&s3, &fb_xs, p, &mut rng);
        let (mitm, _) = solve_m2_mitm(&s3, &fb_xs, p);
        let (exh, _) = solve_m2_exhaustive(&s3, &fb_xs, p);
        assert!(dres.pencil_identity_ok);
        assert!(dres.sylvester_identity_ok);
        assert_eq!(dres.dixon_dim, 8);
        assert_eq!(dres.solutions, exh);
        assert_eq!(mitm, exh);
        assert!(exh.contains(&(fb_xs[0], fb_xs[3])));
    }

    #[test]
    fn test_m3_raw_and_sym_dixon_vs_mitm_vs_exhaustive() {
        let p = 307u64;
        let mut rng = SplitMix64::new(999);
        let curve = generate_prime_order_curve(p, &mut rng);
        let mut ctx = FpCtx::new(p);
        let fb_pts = curve.sample_factor_base(6, &mut rng);
        let fb_xs: Vec<u64> = fb_pts
            .iter()
            .map(|pt| match pt {
                Point::Affine(x, _) => *x,
                Point::Inf => unreachable!(),
            })
            .collect();
        let q_pt = curve.add(curve.add(fb_pts[0], fb_pts[1], &mut ctx), fb_pts[2], &mut ctx);
        let Point::Affine(x_q, _) = q_pt else { unreachable!() };
        let s4 = S4Poly::build(curve.a, curve.b, x_q, &mut ctx);
        let s4_sym = s4.to_symmetric_tripoly(&mut ctx);

        let raw = solve_m3_raw_dixon(&s4, &fb_xs, p, &mut rng);
        let sym = solve_m3_sym_dixon(&s4_sym, &fb_xs, p, &mut rng);
        let (mitm, _) = solve_m3_mitm(curve.a, curve.b, x_q, &s4, &fb_xs, p);
        let exh = solve_m3_exhaustive(&s4, &fb_xs, p);

        assert!(curve.is_on_curve(q_pt));
        assert_eq!(raw.dim, 52); // 6^2 + 16
        assert!(raw.quotient_identity_ok);
        assert_eq!(raw.solutions, exh.ordered);
        assert_eq!(mitm, exh.ordered);
        assert_eq!(sym.distinct_triples, exh.distinct_triples);
        let mut planted = [fb_xs[0], fb_xs[1], fb_xs[2]];
        planted.sort_unstable();
        assert!(exh.distinct_triples.contains(&planted));
    }

    #[test]
    fn test_pollard_rho_w16_verification() {
        let mut rng = SplitMix64::new(20261225);
        let curves = generate_bitlength_curves(12, 2, &mut rng);
        for curve in &curves {
            let mut ctx = FpCtx::new(curve.p);
            for _ in 0..3 {
                let k = 2 + rng.gen_range(curve.order - 3);
                let q = curve.mul(curve.gen, k, &mut ctx);
                let res = pollard_rho_w16(curve, q, 16, &mut rng);
                assert!(res.verified);
                assert_eq!(res.recovered_k, k);
            }
        }
    }
}
