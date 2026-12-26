#![forbid(unsafe_code)]

mod divpoly;
mod ec;
mod fp;
mod poly;
mod prng;

use crate::divpoly::{
    build_mult_polys, divpoly_sequential_cz_scan, form_fk, n_free_curve_divide, MultPolyTable,
};
use crate::ec::{generate_prime_order_curves, random_prime_bits, solve_rho_w16_neg, Curve, Point};
use crate::fp::{discrete_mi_bits, inv_mod, mul_mod, ols_fit, roc_auc};
use crate::poly::{
    berlekamp_factor_sqfree, berlekamp_frobenius_matrix, berlekamp_kernel_basis, cz_factor_sqfree,
    ddf_degree_partition_via_q, poly_deg, poly_eval, poly_pow_mod, poly_product,
    random_irreducible_poly, Poly,
};
use crate::prng::{parse_seed_streams, SplitMix64};
use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

fn fmt_partition(degs: &[usize]) -> String {
    degs.iter()
        .map(|d| d.to_string())
        .collect::<Vec<_>>()
        .join("+")
}

/// Deterministic mixed-degree partition of total degree d into >= 2 irreducible degrees.
fn planted_degree_pattern(d: usize, idx: usize) -> Vec<usize> {
    match d {
        4 => match idx % 3 {
            0 => vec![1, 1, 2],
            1 => vec![1, 3],
            _ => vec![2, 2],
        },
        8 => match idx % 3 {
            0 => vec![1, 2, 2, 3],
            1 => vec![1, 3, 4],
            _ => vec![2, 3, 3],
        },
        12 => match idx % 3 {
            0 => vec![1, 2, 3, 6],
            1 => vec![2, 2, 3, 5],
            _ => vec![1, 3, 4, 4],
        },
        16 => match idx % 3 {
            0 => vec![1, 2, 3, 4, 6],
            1 => vec![2, 3, 5, 6],
            _ => vec![1, 3, 5, 7],
        },
        24 => match idx % 2 {
            0 => vec![1, 2, 3, 4, 6, 8],
            _ => vec![2, 3, 4, 7, 8],
        },
        _ => vec![d],
    }
}

struct Panel1Row {
    bits: u32,
    p: u64,
    degree: usize,
    num_factors: usize,
    dim_ker: usize,
    parity_ok: bool,
    product_ok: bool,
    basis_frob_ok: bool,
    berlekamp_fmuls: u64,
    cz_fmuls: u64,
}

fn run_panel1(
    seed_gen: u64,
    seed_berl: u64,
    seed_cz: u64,
) -> (Vec<Panel1Row>, String) {
    let mut rng_gen = SplitMix64::new(seed_gen);
    let mut rng_berl = SplitMix64::new(seed_berl);
    let mut rng_cz = SplitMix64::new(seed_cz);

    let bit_schedule: [(u32, [usize; 5]); 5] = [
        (12, [4, 4, 4, 4, 4]), // 20
        (14, [4, 4, 4, 4, 4]), // 20
        (16, [4, 4, 4, 4, 4]), // 20
        (18, [4, 4, 4, 4, 2]), // 18
        (20, [4, 4, 4, 4, 2]), // 18 -> total 96
    ];
    let degrees = [4usize, 8, 12, 16, 24];

    let mut rows = Vec::with_capacity(96);
    for &(bits, counts) in &bit_schedule {
        for (d_idx, &deg) in degrees.iter().enumerate() {
            for rep in 0..counts[d_idx] {
                let p = random_prime_bits(bits, &mut rng_gen);
                let pattern = planted_degree_pattern(deg, rep);
                let mut planted: Vec<Poly> = Vec::with_capacity(pattern.len());
                for &fd in &pattern {
                    loop {
                        let irr = random_irreducible_poly(fd, p, &mut rng_gen);
                        if !planted.contains(&irr) {
                            planted.push(irr);
                            break;
                        }
                    }
                }
                planted.sort();
                let mut build_f = 0u64;
                let f = poly_product(&planted, p, &mut build_f);
                assert_eq!(poly_deg(&f) as usize, deg);

                // Verify Frobenius kernel basis vectors satisfy v^p == v mod f
                let mut chk_f = 0u64;
                let (q_mat, _) = berlekamp_frobenius_matrix(&f, p, &mut chk_f);
                let basis = berlekamp_kernel_basis(&q_mat, p, &mut chk_f);
                let mut basis_frob_ok = basis.len() == planted.len();
                for v in &basis {
                    let vp = poly_pow_mod(v, p, &f, p, &mut chk_f);
                    if vp != *v {
                        basis_frob_ok = false;
                    }
                }

                // Exact Berlekamp factorization
                let mut berl_fmuls = 0u64;
                let (berl_facs, dim_ker, _tr) =
                    berlekamp_factor_sqfree(&f, p, &mut rng_berl, &mut berl_fmuls);

                // Exact Cantor-Zassenhaus factorization
                let mut cz_fmuls = 0u64;
                let cz_facs = cz_factor_sqfree(&f, p, &mut rng_cz, &mut cz_fmuls);

                let parity_ok = berl_facs == cz_facs && berl_facs == planted;
                let mut prod_f = 0u64;
                let recon = poly_product(&berl_facs, p, &mut prod_f);
                let product_ok = recon == f;
                assert!(parity_ok, "Panel 1 Berlekamp vs CZ parity failure");
                assert!(product_ok, "Panel 1 product reconstruction failure");
                assert!(basis_frob_ok, "Panel 1 Frobenius kernel basis check failure");
                assert_eq!(dim_ker, planted.len(), "Panel 1 dim ker(Q-I) mismatch");

                rows.push(Panel1Row {
                    bits,
                    p,
                    degree: deg,
                    num_factors: planted.len(),
                    dim_ker,
                    parity_ok,
                    product_ok,
                    basis_frob_ok,
                    berlekamp_fmuls: berl_fmuls,
                    cz_fmuls,
                });
            }
        }
    }

    assert_eq!(rows.len(), 96);
    let exact_parity = rows.iter().filter(|r| r.parity_ok).count();
    let exact_ker = rows.iter().filter(|r| r.dim_ker == r.num_factors).count();
    let exact_prod = rows.iter().filter(|r| r.product_ok).count();
    let exact_frob = rows.iter().filter(|r| r.basis_frob_ok).count();

    // Per-degree OLS slopes of log2(fmul) vs log2(p)
    let mut deg_json = Vec::new();
    let mut max_berl_slope = 0.0f64;
    let mut max_cz_slope = 0.0f64;
    let mut berl_slopes = Vec::new();
    let mut cz_slopes = Vec::new();
    for &deg in &degrees {
        let sub: Vec<&Panel1Row> = rows.iter().filter(|r| r.degree == deg).collect();
        let xs: Vec<f64> = sub.iter().map(|r| (r.p as f64).log2()).collect();
        let yb: Vec<f64> = sub.iter().map(|r| (r.berlekamp_fmuls as f64).log2()).collect();
        let yc: Vec<f64> = sub.iter().map(|r| (r.cz_fmuls as f64).log2()).collect();
        let (sb, _, seb, _) = ols_fit(&xs, &yb);
        let (sc, _, sec, _) = ols_fit(&xs, &yc);
        max_berl_slope = max_berl_slope.max(sb);
        max_cz_slope = max_cz_slope.max(sc);
        berl_slopes.push(sb);
        cz_slopes.push(sc);
        let mean_berl_12 = sub
            .iter()
            .filter(|r| r.bits == 12)
            .map(|r| r.berlekamp_fmuls as f64)
            .sum::<f64>()
            / sub.iter().filter(|r| r.bits == 12).count() as f64;
        let mean_berl_20 = sub
            .iter()
            .filter(|r| r.bits == 20)
            .map(|r| r.berlekamp_fmuls as f64)
            .sum::<f64>()
            / sub.iter().filter(|r| r.bits == 20).count() as f64;
        let mean_cz_12 = sub
            .iter()
            .filter(|r| r.bits == 12)
            .map(|r| r.cz_fmuls as f64)
            .sum::<f64>()
            / sub.iter().filter(|r| r.bits == 12).count() as f64;
        let mean_cz_20 = sub
            .iter()
            .filter(|r| r.bits == 20)
            .map(|r| r.cz_fmuls as f64)
            .sum::<f64>()
            / sub.iter().filter(|r| r.bits == 20).count() as f64;
        deg_json.push(format!(
            concat!(
                "{{\"degree\":{},\"count\":{},\"berlekamp_ols_slope\":{:.6},\"berlekamp_ols_se\":{:.6},",
                "\"cz_ols_slope\":{:.6},\"cz_ols_se\":{:.6},",
                "\"mean_berl_fmuls_12b\":{:.2},\"mean_berl_fmuls_20b\":{:.2},",
                "\"mean_cz_fmuls_12b\":{:.2},\"mean_cz_fmuls_20b\":{:.2}}}"
            ),
            deg,
            sub.len(),
            sb,
            seb,
            sc,
            sec,
            mean_berl_12,
            mean_berl_20,
            mean_cz_12,
            mean_cz_20
        ));
    }
    let mean_berl_slope = berl_slopes.iter().sum::<f64>() / berl_slopes.len() as f64;
    let mean_cz_slope = cz_slopes.iter().sum::<f64>() / cz_slopes.len() as f64;

    let json = format!(
        concat!(
            "{{\"total_polys\":{},\"exact_parity_count\":{},\"exact_ker_dim_count\":{},",
            "\"exact_product_count\":{},\"exact_basis_frob_count\":{},",
            "\"mean_berlekamp_ols_slope\":{:.6},\"max_berlekamp_ols_slope\":{:.6},",
            "\"mean_cz_ols_slope\":{:.6},\"max_cz_ols_slope\":{:.6},",
            "\"by_degree\":[{}]}}"
        ),
        rows.len(),
        exact_parity,
        exact_ker,
        exact_prod,
        exact_frob,
        mean_berl_slope,
        max_berl_slope,
        mean_cz_slope,
        max_cz_slope,
        deg_json.join(",")
    );

    (rows, json)
}

fn run_panel2(
    curves: &[Curve],
    tables: &[MultPolyTable],
    seed_targets: u64,
    seed_cz: u64,
) -> String {
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_cz = SplitMix64::new(seed_cz);
    let ks = [2usize, 3, 5, 7];
    let targets_per_pair = 10usize;

    let mut total_tests = 0usize;
    let mut verified_count = 0usize;
    let mut unique_root_count = 0usize;
    let mut exact_deg_count = 0usize;

    let mut by_k_json = Vec::new();
    let mut max_ols_slope = 0.0f64;

    for &k in &ks {
        let mut xs = Vec::with_capacity(curves.len());
        let mut ys = Vec::with_capacity(curves.len());
        let mut k_verified = 0usize;
        let mut k_unique = 0usize;
        let mut k_deg_ok = 0usize;
        let mut fmuls_12b = Vec::new();
        let mut fmuls_18b = Vec::new();

        for (ci, curve) in curves.iter().enumerate() {
            let k_inv = inv_mod(k as u64, curve.order).expect("gcd(k, N)=1 on prime-order curve");
            let mut sum_fmuls = 0u64;
            for _ in 0..targets_per_pair {
                total_tests += 1;
                let s = 1 + rng_t.next_range(curve.order - 1);
                let q_pt = curve.mul(s, curve.g);
                let expected_p = curve.mul(mul_mod(s, k_inv, curve.order), curve.g);
                let (rec_opt, num_roots, deg_fk, total_fmuls, _rf_fmuls) =
                    n_free_curve_divide(curve, &tables[ci], k, q_pt, &mut rng_cz);
                sum_fmuls += total_fmuls;
                if deg_fk == k * k {
                    exact_deg_count += 1;
                    k_deg_ok += 1;
                }
                if num_roots == 1 {
                    unique_root_count += 1;
                    k_unique += 1;
                }
                let rec = rec_opt.expect("N-free curve division must recover P");
                let ok = rec == expected_p && curve.mul(k as u64, rec) == q_pt;
                assert!(ok, "Panel 2 N-free curve division mismatch");
                verified_count += 1;
                k_verified += 1;
            }
            let mean_f = sum_fmuls as f64 / targets_per_pair as f64;
            xs.push((curve.order as f64).log2());
            ys.push(mean_f.log2());
            if curve.bits == 12 {
                fmuls_12b.push(mean_f);
            } else if curve.bits == 18 {
                fmuls_18b.push(mean_f);
            }
        }
        let (slope, _, se, r2) = ols_fit(&xs, &ys);
        max_ols_slope = max_ols_slope.max(slope);
        let m12 = fmuls_12b.iter().sum::<f64>() / fmuls_12b.len() as f64;
        let m18 = fmuls_18b.iter().sum::<f64>() / fmuls_18b.len() as f64;
        by_k_json.push(format!(
            concat!(
                "{{\"k\":{},\"expected_deg\":{},\"tests\":{},\"verified\":{},\"unique_root\":{},\"exact_deg\":{},",
                "\"ols_fmul_slope\":{:.6},\"ols_fmul_se\":{:.6},\"r2\":{:.6},",
                "\"mean_fmuls_12b\":{:.2},\"mean_fmuls_18b\":{:.2}}}"
            ),
            k,
            k * k,
            curves.len() * targets_per_pair,
            k_verified,
            k_unique,
            k_deg_ok,
            slope,
            se,
            r2,
            m12,
            m18
        ));
    }

    assert_eq!(total_tests, 1120);
    assert_eq!(verified_count, 1120);
    assert_eq!(unique_root_count, 1120);
    assert_eq!(exact_deg_count, 1120);

    format!(
        concat!(
            "{{\"total_curves\":{},\"total_pairs\":{},\"total_tests\":{},",
            "\"verified_count\":{},\"unique_root_count\":{},\"exact_deg_count\":{},",
            "\"max_k_ols_slope\":{:.6},\"by_k\":[{}]}}"
        ),
        curves.len(),
        curves.len() * ks.len(),
        total_tests,
        verified_count,
        unique_root_count,
        exact_deg_count,
        max_ols_slope,
        by_k_json.join(",")
    )
}

fn run_panel3(
    curves: &[Curve],
    tables: &[MultPolyTable],
    seed_targets: u64,
    seed_deg_wall: u64,
) -> String {
    let mut rng = SplitMix64::new(seed_targets);
    let ks = [2usize, 3, 5];
    let targets_per_curve = 500usize;

    // Pre-generate 500 distinct cold targets per curve (14,000 total)
    let mut all_dlogs: Vec<Vec<(u64, Point)>> = Vec::with_capacity(curves.len());
    for curve in curves {
        let mut v = Vec::with_capacity(targets_per_curve);
        for _ in 0..targets_per_curve {
            let dlog = 1 + rng.next_range(curve.order - 1);
            let q_pt = curve.mul(dlog, curve.g);
            v.push((dlog, q_pt));
        }
        all_dlogs.push(v);
    }

    let mut total_factorizations = 0usize;
    let mut single_linear_verified = 0usize;
    let mut extra_fp_roots_total = 0usize;
    let mut ddf_ker_dim_matches = 0usize;
    let mut orbit_invariant_pairs = 0usize;
    let mut trace_eq_one_count = 0usize;

    let mut max_within_curve_auc_dev = 0.0f64;
    let mut max_q10_auc_dev = 0.0f64;
    let mut max_mi_bc_all = 0.0f64;
    let mut by_k_json = Vec::new();

    for &k in &ks {
        let mut pooled_dim: Vec<u64> = Vec::with_capacity(curves.len() * targets_per_curve);
        let mut pooled_prof: Vec<u64> = Vec::with_capacity(curves.len() * targets_per_curve);
        let mut pooled_q10_bin: Vec<u64> = Vec::with_capacity(curves.len() * targets_per_curve);
        let mut pooled_q10_lsb: Vec<u64> = Vec::with_capacity(curves.len() * targets_per_curve);
        let mut pooled_msb: Vec<u8> = Vec::with_capacity(curves.len() * targets_per_curve);
        let mut pooled_lsb: Vec<u8> = Vec::with_capacity(curves.len() * targets_per_curve);
        let mut pooled_mod3: Vec<u8> = Vec::with_capacity(curves.len() * targets_per_curve);
        let mut pooled_mod3_eq0: Vec<u8> = Vec::with_capacity(curves.len() * targets_per_curve);

        let mut profile_to_id: BTreeMap<String, u64> = BTreeMap::new();
        let mut profile_counts: BTreeMap<String, usize> = BTreeMap::new();
        let mut dim_hist: BTreeMap<usize, usize> = BTreeMap::new();

        let mut per_curve_auc_dim_msb = Vec::with_capacity(curves.len());
        let mut per_curve_auc_dim_lsb = Vec::with_capacity(curves.len());
        let mut per_curve_auc_dim_m3 = Vec::with_capacity(curves.len());
        let mut per_curve_mi_dim_msb = Vec::with_capacity(curves.len());

        for (ci, curve) in curves.iter().enumerate() {
            let mut curve_dims = Vec::with_capacity(targets_per_curve);
            let mut curve_msbs = Vec::with_capacity(targets_per_curve);
            let mut curve_lsbs = Vec::with_capacity(targets_per_curve);
            let mut curve_m3s = Vec::with_capacity(targets_per_curve);
            let mut first_profile: Option<String> = None;
            let mut curve_orbit_const = true;

            for &(dlog, q_pt) in &all_dlogs[ci] {
                let Point::Aff(x_q, _) = q_pt else {
                    unreachable!();
                };
                let mut fmuls = 0u64;
                let fk = form_fk(&tables[ci], k, x_q, &mut fmuls);
                let (q_mat, tr_q) = berlekamp_frobenius_matrix(&fk, curve.p, &mut fmuls);
                if tr_q == 1 {
                    trace_eq_one_count += 1;
                }
                let q10 = q_mat[1][0];
                let basis = berlekamp_kernel_basis(&q_mat, curve.p, &mut fmuls);
                let dim_ker = basis.len();
                let degs = ddf_degree_partition_via_q(&fk, &q_mat, curve.p, &mut fmuls);
                total_factorizations += 1;

                if degs.len() == dim_ker {
                    ddf_ker_dim_matches += 1;
                }
                let lin_count = degs.iter().filter(|&&d| d == 1).count();
                if lin_count == 1 {
                    single_linear_verified += 1;
                } else {
                    extra_fp_roots_total += lin_count.saturating_sub(1);
                }

                let prof_str = fmt_partition(&degs);
                if let Some(ref fp0) = first_profile {
                    if fp0 != &prof_str {
                        curve_orbit_const = false;
                    }
                } else {
                    first_profile = Some(prof_str.clone());
                }

                let next_id = profile_to_id.len() as u64;
                let pid = *profile_to_id.entry(prof_str.clone()).or_insert(next_id);
                *profile_counts.entry(prof_str).or_insert(0) += 1;
                *dim_hist.entry(dim_ker).or_insert(0) += 1;

                let msb = u8::from(2 * dlog >= curve.order);
                let lsb = (dlog & 1) as u8;
                let m3 = (dlog % 3) as u8;
                let m3_eq0 = u8::from(m3 == 0);

                curve_dims.push(dim_ker as u64);
                curve_msbs.push(msb);
                curve_lsbs.push(lsb);
                curve_m3s.push(m3_eq0);

                pooled_dim.push(dim_ker as u64);
                pooled_prof.push(pid);
                pooled_q10_lsb.push(q10 & 1);
                pooled_q10_bin.push((q10 * 16) / curve.p);
                pooled_msb.push(msb);
                pooled_lsb.push(lsb);
                pooled_mod3.push(m3);
                pooled_mod3_eq0.push(m3_eq0);
            }
            if curve_orbit_const {
                orbit_invariant_pairs += 1;
            }
            let a_m = roc_auc(&curve_dims, &curve_msbs);
            let a_l = roc_auc(&curve_dims, &curve_lsbs);
            let a_3 = roc_auc(&curve_dims, &curve_m3s);
            let (_, mi_c) = discrete_mi_bits(&curve_dims, &curve_msbs);
            per_curve_auc_dim_msb.push(a_m);
            per_curve_auc_dim_lsb.push(a_l);
            per_curve_auc_dim_m3.push(a_3);
            per_curve_mi_dim_msb.push(mi_c);
            for &a in &[a_m, a_l, a_3] {
                max_within_curve_auc_dev = max_within_curve_auc_dev.max((a - 0.5).abs());
            }
        }

        let auc_dim_msb = roc_auc(&pooled_dim, &pooled_msb);
        let auc_dim_lsb = roc_auc(&pooled_dim, &pooled_lsb);
        let auc_dim_m3 = roc_auc(&pooled_dim, &pooled_mod3_eq0);
        let auc_prof_msb = roc_auc(&pooled_prof, &pooled_msb);
        let auc_q10_msb = roc_auc(&pooled_q10_bin, &pooled_msb);
        let auc_q10_lsb = roc_auc(&pooled_q10_bin, &pooled_lsb);
        let auc_q10_m3 = roc_auc(&pooled_q10_bin, &pooled_mod3_eq0);

        let (mi_dim_msb_raw, mi_dim_msb_bc) = discrete_mi_bits(&pooled_dim, &pooled_msb);
        let (_, mi_dim_lsb_bc) = discrete_mi_bits(&pooled_dim, &pooled_lsb);
        let (_, mi_dim_m3_bc) = discrete_mi_bits(&pooled_dim, &pooled_mod3);
        let (_, mi_prof_msb_bc) = discrete_mi_bits(&pooled_prof, &pooled_msb);
        let (_, mi_prof_lsb_bc) = discrete_mi_bits(&pooled_prof, &pooled_lsb);
        let (_, mi_prof_m3_bc) = discrete_mi_bits(&pooled_prof, &pooled_mod3);
        let (_, mi_q10_msb_bc) = discrete_mi_bits(&pooled_q10_lsb, &pooled_msb);
        let (_, mi_q10_lsb_bc) = discrete_mi_bits(&pooled_q10_lsb, &pooled_lsb);

        for &a in &[auc_q10_msb, auc_q10_lsb, auc_q10_m3] {
            max_q10_auc_dev = max_q10_auc_dev.max((a - 0.5).abs());
        }
        for &m in &[
            mi_dim_msb_bc,
            mi_dim_lsb_bc,
            mi_dim_m3_bc,
            mi_prof_msb_bc,
            mi_prof_lsb_bc,
            mi_prof_m3_bc,
            mi_q10_msb_bc,
            mi_q10_lsb_bc,
        ] {
            max_mi_bc_all = max_mi_bc_all.max(m);
        }

        let mean_curve_auc_dim_msb =
            per_curve_auc_dim_msb.iter().sum::<f64>() / per_curve_auc_dim_msb.len() as f64;
        let mean_curve_auc_dim_lsb =
            per_curve_auc_dim_lsb.iter().sum::<f64>() / per_curve_auc_dim_lsb.len() as f64;
        let mean_curve_auc_dim_m3 =
            per_curve_auc_dim_m3.iter().sum::<f64>() / per_curve_auc_dim_m3.len() as f64;
        let mean_curve_mi_dim =
            per_curve_mi_dim_msb.iter().sum::<f64>() / per_curve_mi_dim_msb.len() as f64;

        let prof_summary: Vec<String> = profile_counts
            .iter()
            .map(|(k_s, v)| format!("\"{}\":{}", k_s, v))
            .collect();
        let dim_summary: Vec<String> = dim_hist
            .iter()
            .map(|(dk, v)| format!("\"{}\":{}", dk, v))
            .collect();

        by_k_json.push(format!(
            concat!(
                "{{\"k\":{},\"deg_fk\":{},\"targets\":{},",
                "\"within_curve_auc_dim_msb\":{:.6},\"within_curve_auc_dim_lsb\":{:.6},",
                "\"within_curve_auc_dim_mod3\":{:.6},\"within_curve_mi_dim_bc\":{:.6},",
                "\"pooled_auc_dim_msb\":{:.6},\"pooled_auc_dim_lsb\":{:.6},\"pooled_auc_dim_mod3\":{:.6},",
                "\"pooled_auc_prof_msb\":{:.6},\"pooled_auc_q10_msb\":{:.6},\"pooled_auc_q10_lsb\":{:.6},\"pooled_auc_q10_mod3\":{:.6},",
                "\"mi_dim_msb_raw\":{:.6},\"mi_dim_msb_bc\":{:.6},\"mi_dim_lsb_bc\":{:.6},\"mi_dim_mod3_bc\":{:.6},",
                "\"mi_prof_msb_bc\":{:.6},\"mi_prof_lsb_bc\":{:.6},\"mi_prof_mod3_bc\":{:.6},",
                "\"mi_q10_msb_bc\":{:.6},\"mi_q10_lsb_bc\":{:.6},",
                "\"dim_hist\":{{{}}},\"degree_partitions\":{{{}}}}}"
            ),
            k,
            k * k,
            curves.len() * targets_per_curve,
            mean_curve_auc_dim_msb,
            mean_curve_auc_dim_lsb,
            mean_curve_auc_dim_m3,
            mean_curve_mi_dim,
            auc_dim_msb,
            auc_dim_lsb,
            auc_dim_m3,
            auc_prof_msb,
            auc_q10_msb,
            auc_q10_lsb,
            auc_q10_m3,
            mi_dim_msb_raw,
            mi_dim_msb_bc,
            mi_dim_lsb_bc,
            mi_dim_m3_bc,
            mi_prof_msb_bc,
            mi_prof_lsb_bc,
            mi_prof_m3_bc,
            mi_q10_msb_bc,
            mi_q10_lsb_bc,
            dim_summary.join(","),
            prof_summary.join(",")
        ));
    }

    assert_eq!(total_factorizations, 42_000);
    assert_eq!(single_linear_verified, 42_000);
    assert_eq!(extra_fp_roots_total, 0);
    assert_eq!(ddf_ker_dim_matches, 42_000);
    assert_eq!(trace_eq_one_count, 42_000);
    assert_eq!(orbit_invariant_pairs, curves.len() * ks.len());

    // Panel 3B: Exact Quadratic/Cubic Degree Blowup Wall for k = 1..15
    let mut rng_dw = SplitMix64::new(seed_deg_wall);
    let wall_curve = &curves[0]; // 12b cold prime-order curve
    let wall_table = build_mult_polys(wall_curve, 15);
    let base_s = 1 + rng_dw.next_range(wall_curve.order - 1);
    let base_p = wall_curve.mul(base_s, wall_curve.g);
    let Point::Aff(x_p, _) = base_p else {
        unreachable!();
    };

    let mut deg_rows = Vec::with_capacity(15);
    let mut cum_deg = 0u64;
    let mut exact_deg_wall_count = 0usize;
    let mut exact_cum_formula_count = 0usize;
    let mut root_vanish_count = 0usize;

    let mut log_k_all = Vec::new();
    let mut log_deg_all = Vec::new();
    let mut log_m_tail = Vec::new();
    let mut log_cum_tail = Vec::new();

    for k in 1..=15usize {
        let q_k = wall_curve.mul(k as u64, base_p);
        let Point::Aff(x_qk, _) = q_k else {
            unreachable!();
        };
        let mut f_tmp = 0u64;
        let fk = form_fk(&wall_table, k, x_qk, &mut f_tmp);
        let deg_fk = poly_deg(&fk) as u64;
        let val_at_p = poly_eval(&fk, x_p, wall_curve.p, &mut f_tmp);
        assert_eq!(deg_fk, (k * k) as u64);
        assert_eq!(val_at_p, 0);
        exact_deg_wall_count += 1;
        root_vanish_count += 1;

        cum_deg += deg_fk;
        let m64 = k as u64;
        let closed = m64 * (m64 + 1) * (2 * m64 + 1) / 6;
        assert_eq!(cum_deg, closed);
        exact_cum_formula_count += 1;

        log_k_all.push((k as f64).log2());
        log_deg_all.push((deg_fk as f64).log2());
        if k >= 4 {
            log_m_tail.push((k as f64).log2());
            log_cum_tail.push((cum_deg as f64).log2());
        }

        deg_rows.push(format!(
            "{{\"k\":{},\"deg_fk\":{},\"cum_deg\":{},\"formula_closed\":{},\"root_vanishes\":true,\"build_fmuls\":{}}}",
            k, deg_fk, cum_deg, closed, wall_table.build_fmuls[k]
        ));
    }

    let (deg_ols_slope, _, _, _) = ols_fit(&log_k_all, &log_deg_all);
    let (cum_ols_slope_tail, _, cum_ols_se_tail, cum_r2_tail) =
        ols_fit(&log_m_tail, &log_cum_tail);

    format!(
        concat!(
            "{{\"total_curves\":{},\"targets_per_curve\":{},\"total_cold_targets\":{},",
            "\"total_factorizations\":{},\"single_linear_verified\":{},\"extra_fp_roots_total\":{},",
            "\"ddf_ker_dim_matches\":{},\"trace_eq_one_count\":{},\"orbit_invariant_pairs\":{},\"total_curve_k_pairs\":{},",
            "\"max_within_curve_auc_dev\":{:.6},\"max_q10_pooled_auc_dev\":{:.6},\"max_mi_bc_bits\":{:.6},",
            "\"by_k\":[{}],",
            "\"panel3b_degree_wall\":{{\"k_min\":1,\"k_max\":15,\"exact_deg_count\":{},",
            "\"exact_cum_formula_count\":{},\"root_vanish_count\":{},",
            "\"deg_ols_slope\":{:.6},\"cum_deg_ols_slope_4_15\":{:.6},\"cum_deg_ols_se\":{:.6},\"cum_deg_r2\":{:.6},",
            "\"rows\":[{}]}}}}"
        ),
        curves.len(),
        targets_per_curve,
        curves.len() * targets_per_curve,
        total_factorizations,
        single_linear_verified,
        extra_fp_roots_total,
        ddf_ker_dim_matches,
        trace_eq_one_count,
        orbit_invariant_pairs,
        curves.len() * ks.len(),
        max_within_curve_auc_dev,
        max_q10_auc_dev,
        max_mi_bc_all,
        by_k_json.join(","),
        exact_deg_wall_count,
        exact_cum_formula_count,
        root_vanish_count,
        deg_ols_slope,
        cum_ols_slope_tail,
        cum_ols_se_tail,
        cum_r2_tail,
        deg_rows.join(",")
    )
}

fn run_panel4(
    curves: &[Curve],
    tables: &[MultPolyTable],
    seed_targets: u64,
    seed_rho: u64,
    seed_berl_rho: u64,
) -> String {
    let mut rng_t = SplitMix64::new(seed_targets);
    let mut rng_cz = SplitMix64::new(seed_targets ^ 0xA5A5_5A5A);
    let seeds_per_curve = 4usize;

    let mut smallk_verified = 0usize;
    let mut rho_verified = 0usize;
    let mut berl_rho_verified = 0usize;
    let mut scan_verified = 0usize;

    let mut rho_wins_vs_berl_fmuls = 0usize;
    let mut rho_wins_vs_scan_steps = 0usize;
    let mut rho_wins_vs_scan_fmuls = 0usize;

    let mut log_n_vec = Vec::with_capacity(curves.len());
    let mut log_smallk_f = Vec::with_capacity(curves.len());
    let mut log_rho_steps = Vec::with_capacity(curves.len());
    let mut log_rho_f = Vec::with_capacity(curves.len());
    let mut log_berl_steps = Vec::with_capacity(curves.len());
    let mut log_berl_f = Vec::with_capacity(curves.len());
    let mut log_scan_steps = Vec::with_capacity(curves.len());
    let mut log_scan_f = Vec::with_capacity(curves.len());

    let mut overhead_ratios = Vec::with_capacity(curves.len());
    let mut rho_s_ratios = Vec::with_capacity(curves.len());
    let mut max_rho_restarts = 0u64;

    struct BitsRow {
        order: f64,
        sk_f: f64,
        rho_st: f64,
        rho_f: f64,
        berl_st: f64,
        berl_f: f64,
        scan_st: f64,
        scan_f: f64,
    }
    let mut by_bits_acc: BTreeMap<u32, Vec<BitsRow>> = BTreeMap::new();

    for (ci, curve) in curves.iter().enumerate() {
        let mut c_smallk_f = 0u64;
        let mut c_rho_steps = 0u64;
        let mut c_rho_f = 0u64;
        let mut c_berl_steps = 0u64;
        let mut c_berl_f = 0u64;
        let mut c_scan_steps = 0u64;
        let mut c_scan_f = 0u64;

        let k_ctrl = 3usize;
        let k_ctrl_inv = inv_mod(k_ctrl as u64, curve.order).unwrap();

        for s_idx in 0..seeds_per_curve {
            let secret_k = 1 + rng_t.next_range(curve.order - 1);
            let q_pt = curve.mul(secret_k, curve.g);

            // Arm 1: small_k_divpoly_cz_control (k = 3 N-free exact curve division)
            let expected_p = curve.mul(mul_mod(secret_k, k_ctrl_inv, curve.order), curve.g);
            let (rec_p, num_r, deg_f, fm_sk, _rf_sk) =
                n_free_curve_divide(curve, &tables[ci], k_ctrl, q_pt, &mut rng_cz);
            assert_eq!(num_r, 1);
            assert_eq!(deg_f, 9);
            assert_eq!(rec_p, Some(expected_p));
            smallk_verified += 1;
            c_smallk_f += fm_sk;

            // Arm 2: pollard_rho_w16_neg
            let r_seed = seed_rho
                .wrapping_add((ci as u64) * 1009)
                .wrapping_add((s_idx as u64) * 97);
            let res_rho = solve_rho_w16_neg(curve, q_pt, r_seed, |pt, _fm| match pt {
                Point::Inf => 0,
                Point::Aff(x, _) => (x as usize) & 15,
            });
            assert_eq!(res_rho.recovered_k, secret_k);
            assert_eq!(curve.mul(res_rho.recovered_k, curve.g), q_pt);
            rho_verified += 1;
            c_rho_steps += res_rho.steps;
            c_rho_f += res_rho.fmuls;
            max_rho_restarts = max_rho_restarts.max(res_rho.restarts);

            // Arm 3: berlekamp_splitting_guided_rho (exact F_3(x) deg-9 Berlekamp matrix Q & ker(Q-I) per step)
            let br_seed = seed_berl_rho
                .wrapping_add((ci as u64) * 1009)
                .wrapping_add((s_idx as u64) * 97);
            let tbl = &tables[ci];
            let p = curve.p;
            let res_berl = solve_rho_w16_neg(curve, q_pt, br_seed, |pt, fm| match pt {
                Point::Inf => 0,
                Point::Aff(x, _) => {
                    let fk = form_fk(tbl, 3, x, fm);
                    let (q_mat, tr_q) = berlekamp_frobenius_matrix(&fk, p, fm);
                    let basis = berlekamp_kernel_basis(&q_mat, p, fm);
                    let dim = basis.len() as u64;
                    ((dim ^ tr_q ^ x) as usize) & 15
                }
            });
            assert_eq!(res_berl.recovered_k, secret_k);
            assert_eq!(curve.mul(res_berl.recovered_k, curve.g), q_pt);
            berl_rho_verified += 1;
            c_berl_steps += res_berl.steps;
            c_berl_f += res_berl.fmuls;

            // Arm 4: divpoly_sequential_cz_scan (live small-k CZ + exact sequential F_k(x(G))==0 scan)
            let (rec_scan, steps_scan, fm_scan) =
                divpoly_sequential_cz_scan(curve, &tables[ci], q_pt, &mut rng_cz);
            assert_eq!(rec_scan, secret_k);
            assert_eq!(curve.mul(rec_scan, curve.g), q_pt);
            scan_verified += 1;
            c_scan_steps += steps_scan;
            c_scan_f += fm_scan;
        }

        let sc = seeds_per_curve as f64;
        let m_sk_f = c_smallk_f as f64 / sc;
        let m_rho_st = c_rho_steps as f64 / sc;
        let m_rho_f = c_rho_f as f64 / sc;
        let m_berl_st = c_berl_steps as f64 / sc;
        let m_berl_f = c_berl_f as f64 / sc;
        let m_scan_st = c_scan_steps as f64 / sc;
        let m_scan_f = c_scan_f as f64 / sc;

        if m_rho_f < m_berl_f {
            rho_wins_vs_berl_fmuls += 1;
        }
        if m_rho_st < m_scan_st {
            rho_wins_vs_scan_steps += 1;
        }
        if m_rho_f < m_scan_f {
            rho_wins_vs_scan_fmuls += 1;
        }

        overhead_ratios.push(m_berl_f / m_rho_f);
        rho_s_ratios.push(m_rho_st / (curve.order as f64).sqrt());

        log_n_vec.push((curve.order as f64).log2());
        log_smallk_f.push(m_sk_f.log2());
        log_rho_steps.push(m_rho_st.log2());
        log_rho_f.push(m_rho_f.log2());
        log_berl_steps.push(m_berl_st.log2());
        log_berl_f.push(m_berl_f.log2());
        log_scan_steps.push(m_scan_st.log2());
        log_scan_f.push(m_scan_f.log2());

        by_bits_acc.entry(curve.bits).or_default().push(BitsRow {
            order: curve.order as f64,
            sk_f: m_sk_f,
            rho_st: m_rho_st,
            rho_f: m_rho_f,
            berl_st: m_berl_st,
            berl_f: m_berl_f,
            scan_st: m_scan_st,
            scan_f: m_scan_f,
        });
    }

    let (sk_f_slope, _, sk_f_se, _) = ols_fit(&log_n_vec, &log_smallk_f);
    let (rho_st_slope, _, rho_st_se, _) = ols_fit(&log_n_vec, &log_rho_steps);
    let (rho_f_slope, _, rho_f_se, _) = ols_fit(&log_n_vec, &log_rho_f);
    let (berl_st_slope, _, berl_st_se, _) = ols_fit(&log_n_vec, &log_berl_steps);
    let (berl_f_slope, _, berl_f_se, _) = ols_fit(&log_n_vec, &log_berl_f);
    let (scan_st_slope, _, scan_st_se, _) = ols_fit(&log_n_vec, &log_scan_steps);
    let (scan_f_slope, _, scan_f_se, _) = ols_fit(&log_n_vec, &log_scan_f);

    let mean_berl_overhead = overhead_ratios.iter().sum::<f64>() / overhead_ratios.len() as f64;
    let min_berl_overhead = overhead_ratios
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let mean_rho_s = rho_s_ratios.iter().sum::<f64>() / rho_s_ratios.len() as f64;

    let mut by_bits_json = Vec::new();
    let mut scan_18b_step_ratio = 0.0f64;
    let mut scan_18b_fmul_ratio = 0.0f64;
    let mut berl_18b_fmul_ratio = 0.0f64;

    for (&bits, vals) in &by_bits_acc {
        let cnt = vals.len() as f64;
        let mean_n = vals.iter().map(|v| v.order).sum::<f64>() / cnt;
        let sk_f = vals.iter().map(|v| v.sk_f).sum::<f64>() / cnt;
        let rho_st = vals.iter().map(|v| v.rho_st).sum::<f64>() / cnt;
        let rho_f = vals.iter().map(|v| v.rho_f).sum::<f64>() / cnt;
        let berl_st = vals.iter().map(|v| v.berl_st).sum::<f64>() / cnt;
        let berl_f = vals.iter().map(|v| v.berl_f).sum::<f64>() / cnt;
        let scan_st = vals.iter().map(|v| v.scan_st).sum::<f64>() / cnt;
        let scan_f = vals.iter().map(|v| v.scan_f).sum::<f64>() / cnt;
        if bits == 18 {
            scan_18b_step_ratio = scan_st / rho_st;
            scan_18b_fmul_ratio = scan_f / rho_f;
            berl_18b_fmul_ratio = berl_f / rho_f;
        }
        by_bits_json.push(format!(
            concat!(
                "{{\"bits\":{},\"mean_order\":{:.1},\"smallk_fmuls\":{:.1},",
                "\"rho_steps\":{:.1},\"rho_fmuls\":{:.1},",
                "\"berl_rho_steps\":{:.1},\"berl_rho_fmuls\":{:.1},",
                "\"scan_steps\":{:.1},\"scan_fmuls\":{:.1},",
                "\"berl_vs_rho_fmul_ratio\":{:.2},\"scan_vs_rho_step_ratio\":{:.2},\"scan_vs_rho_fmul_ratio\":{:.2}}}"
            ),
            bits,
            mean_n,
            sk_f,
            rho_st,
            rho_f,
            berl_st,
            berl_f,
            scan_st,
            scan_f,
            berl_f / rho_f,
            scan_st / rho_st,
            scan_f / rho_f
        ));
    }

    assert_eq!(smallk_verified, 112);
    assert_eq!(rho_verified, 112);
    assert_eq!(berl_rho_verified, 112);
    assert_eq!(scan_verified, 112);

    format!(
        concat!(
            "{{\"total_curves\":{},\"seeds_per_curve\":{},\"total_solves_per_arm\":{},",
            "\"smallk_verified\":{},\"rho_verified\":{},\"berl_rho_verified\":{},\"scan_verified\":{},",
            "\"rho_wins_vs_berl_fmuls\":{},\"rho_wins_vs_scan_steps\":{},\"rho_wins_vs_scan_fmuls\":{},",
            "\"smallk_fmul_ols_slope\":{:.6},\"smallk_fmul_ols_se\":{:.6},",
            "\"rho_steps_ols_slope\":{:.6},\"rho_steps_ols_se\":{:.6},\"rho_fmul_ols_slope\":{:.6},\"rho_fmul_ols_se\":{:.6},",
            "\"berl_rho_steps_ols_slope\":{:.6},\"berl_rho_steps_ols_se\":{:.6},\"berl_rho_fmul_ols_slope\":{:.6},\"berl_rho_fmul_ols_se\":{:.6},",
            "\"scan_steps_ols_slope\":{:.6},\"scan_steps_ols_se\":{:.6},\"scan_fmul_ols_slope\":{:.6},\"scan_fmul_ols_se\":{:.6},",
            "\"mean_rho_S\":{:.6},\"max_rho_restarts\":{},",
            "\"mean_berl_fmul_overhead_vs_rho\":{:.3},\"min_berl_fmul_overhead_vs_rho\":{:.3},",
            "\"berl_18b_fmul_ratio\":{:.3},\"scan_18b_step_ratio\":{:.3},\"scan_18b_fmul_ratio\":{:.3},",
            "\"by_bits\":[{}]}}"
        ),
        curves.len(),
        seeds_per_curve,
        curves.len() * seeds_per_curve,
        smallk_verified,
        rho_verified,
        berl_rho_verified,
        scan_verified,
        rho_wins_vs_berl_fmuls,
        rho_wins_vs_scan_steps,
        rho_wins_vs_scan_fmuls,
        sk_f_slope,
        sk_f_se,
        rho_st_slope,
        rho_st_se,
        rho_f_slope,
        rho_f_se,
        berl_st_slope,
        berl_st_se,
        berl_f_slope,
        berl_f_se,
        scan_st_slope,
        scan_st_se,
        scan_f_slope,
        scan_f_se,
        mean_rho_s,
        max_rho_restarts,
        mean_berl_overhead,
        min_berl_overhead,
        berl_18b_fmul_ratio,
        scan_18b_step_ratio,
        scan_18b_fmul_ratio,
        by_bits_json.join(",")
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path = String::new();
    let mut out_path = String::new();
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                seeds_path = args[i].clone();
            }
            "--out" => {
                i += 1;
                out_path = args[i].clone();
            }
            other => panic!("unknown arg: {other}"),
        }
        i += 1;
    }
    assert!(!seeds_path.is_empty(), "missing --seeds");
    assert!(!out_path.is_empty(), "missing --out");

    let t0 = Instant::now();
    let seeds_text = fs::read_to_string(&seeds_path).expect("read SEEDS.json");
    let streams = parse_seed_streams(&seeds_text);

    let get_seed = |k: &str| -> u64 {
        *streams
            .get(k)
            .unwrap_or_else(|| panic!("missing seed stream {k}"))
    };

    // Panel 1: 96 planted polynomials (deg 4..24, 12..20b)
    let t_p1 = Instant::now();
    let (_p1_rows, p1_json) = run_panel1(
        get_seed("panel1_poly_gen"),
        get_seed("panel1_berlekamp_rng"),
        get_seed("panel1_cz_rng"),
    );
    let p1_ms = t_p1.elapsed().as_millis();

    // Generate 28 cold prime-order E(F_p) curves across 12..18b (4 per bit length)
    let mut rng_curves = SplitMix64::new(get_seed("panel2_curve_gen"));
    let mut curves = Vec::with_capacity(28);
    for bits in 12..=18u32 {
        let mut batch = generate_prime_order_curves(bits, 4, &mut rng_curves);
        curves.append(&mut batch);
    }
    assert_eq!(curves.len(), 28);

    // Precompute exact (phi_k, psi_k^2) up to k = 7 for all 28 curves
    let tables: Vec<MultPolyTable> = curves.iter().map(|c| build_mult_polys(c, 7)).collect();

    // Panel 2: 1,120 N-free small-known-k curve-division tests
    let t_p2 = Instant::now();
    let p2_json = run_panel2(
        &curves,
        &tables,
        get_seed("panel2_div_targets"),
        get_seed("panel2_cz_rng"),
    );
    let p2_ms = t_p2.elapsed().as_millis();

    // Panel 3: 14,000 cold targets x k in {2,3,5} Berlekamp splitting audit + k=1..15 degree wall
    let t_p3 = Instant::now();
    let p3_json = run_panel3(
        &curves,
        &tables,
        get_seed("panel3_leakage_targets"),
        get_seed("panel3_deg_wall_curve"),
    );
    let p3_ms = t_p3.elapsed().as_millis();

    // Panel 4: Head-to-head E2E benchmarks across 28 curves x 4 seeds = 112 solves/arm
    let t_p4 = Instant::now();
    let p4_json = run_panel4(
        &curves,
        &tables,
        get_seed("panel4_e2e_targets"),
        get_seed("panel4_rho_walks"),
        get_seed("panel4_berlekamp_rho"),
    );
    let p4_ms = t_p4.elapsed().as_millis();

    let total_ms = t0.elapsed().as_millis();

    let curves_json: Vec<String> = curves
        .iter()
        .map(|c| {
            let Point::Aff(gx, gy) = c.g else {
                unreachable!();
            };
            format!(
                "{{\"bits\":{},\"p\":{},\"a\":{},\"b\":{},\"order\":{},\"gx\":{},\"gy\":{}}}",
                c.bits, c.p, c.a, c.b, c.order, gx, gy
            )
        })
        .collect();

    let full_json = format!(
        concat!(
            "{{\n",
            "  \"study_id\": \"PRIME-BERLEKAMP-CZ-DIVPOLY-FACTORIZATION-WALL-20261225\",\n",
            "  \"experiment_id\": \"EXP-PBCZ-001\",\n",
            "  \"timing_ms\": {{\"panel1\":{},\"panel2\":{},\"panel3\":{},\"panel4\":{},\"total\":{}}},\n",
            "  \"curves\": [{}],\n",
            "  \"panel1_summary\": {},\n",
            "  \"panel2_summary\": {},\n",
            "  \"panel3_summary\": {},\n",
            "  \"panel4_summary\": {}\n",
            "}}\n"
        ),
        p1_ms,
        p2_ms,
        p3_ms,
        p4_ms,
        total_ms,
        curves_json.join(","),
        p1_json,
        p2_json,
        p3_json,
        p4_json
    );

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create out parent dir");
    }
    fs::write(&out_path, full_json).expect("write results.json");
    eprintln!(
        "Wave 87D complete in {} ms (P1={}ms P2={}ms P3={}ms P4={}ms) -> {}",
        total_ms, p1_ms, p2_ms, p3_ms, p4_ms, out_path
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fp::{inv_mod_c, mul_mod_c};
    use crate::poly::poly_eval;

    #[test]
    fn test_berlekamp_vs_cz_exact_parity() {
        let mut rng_g = SplitMix64::new(1111);
        let mut rng_b = SplitMix64::new(2222);
        let mut rng_c = SplitMix64::new(3333);
        let p = random_prime_bits(14, &mut rng_g);
        let mut planted = vec![
            random_irreducible_poly(1, p, &mut rng_g),
            random_irreducible_poly(2, p, &mut rng_g),
            random_irreducible_poly(3, p, &mut rng_g),
            random_irreducible_poly(4, p, &mut rng_g),
        ];
        planted.sort();
        let mut fm = 0u64;
        let f = poly_product(&planted, p, &mut fm);
        let (bf, dim_ker, _) = berlekamp_factor_sqfree(&f, p, &mut rng_b, &mut fm);
        let cf = cz_factor_sqfree(&f, p, &mut rng_c, &mut fm);
        assert_eq!(dim_ker, 4);
        assert_eq!(bf, planted);
        assert_eq!(cf, planted);
    }

    #[test]
    fn test_division_polys_exact_up_to_k15() {
        let mut rng = SplitMix64::new(4242);
        let curves = generate_prime_order_curves(12, 1, &mut rng);
        let c = &curves[0];
        let tbl = build_mult_polys(c, 15);
        let p_pt = c.mul(73, c.g);
        let Point::Aff(xp, _) = p_pt else {
            panic!("not affine");
        };
        let mut fm = 0u64;
        for k in 1..=15usize {
            let kp = c.mul(k as u64, p_pt);
            let Point::Aff(xkp, _) = kp else {
                panic!("not affine");
            };
            assert_eq!(poly_deg(&tbl.phi[k]) as usize, k * k);
            assert_eq!(poly_deg(&tbl.psi_sq[k]) as usize, k * k - 1);
            let num = poly_eval(&tbl.phi[k], xp, c.p, &mut fm);
            let den = poly_eval(&tbl.psi_sq[k], xp, c.p, &mut fm);
            let inv_den = inv_mod_c(den, c.p, &mut fm).unwrap();
            assert_eq!(mul_mod_c(num, inv_den, c.p, &mut fm), xkp);
            let fk = form_fk(&tbl, k, xkp, &mut fm);
            assert_eq!(poly_eval(&fk, xp, c.p, &mut fm), 0);
        }
    }

    #[test]
    fn test_n_free_division_and_twist_exclusion() {
        let mut rng = SplitMix64::new(7777);
        let curves = generate_prime_order_curves(12, 2, &mut rng);
        for c in &curves {
            let tbl = build_mult_polys(c, 7);
            for &k in &[2usize, 3, 5, 7] {
                let s = 1 + rng.next_range(c.order - 1);
                let q = c.mul(s, c.g);
                let (rec, nr, deg, _, _) = n_free_curve_divide(c, &tbl, k, q, &mut rng);
                assert_eq!(nr, 1, "prime-order curve must have unique F_p root (no twist root)");
                assert_eq!(deg, k * k);
                assert_eq!(c.mul(k as u64, rec.unwrap()), q);
            }
        }
    }

    #[test]
    fn test_frobenius_orbit_invariance_across_targets() {
        let mut rng = SplitMix64::new(9090);
        let c = &generate_prime_order_curves(12, 1, &mut rng)[0];
        let tbl = build_mult_polys(c, 5);
        for &k in &[2usize, 3, 5] {
            let mut prev_part: Option<Vec<usize>> = None;
            for t in 1..=20u64 {
                let Point::Aff(xq, _) = c.mul(t * 17, c.g) else {
                    panic!();
                };
                let mut fm = 0u64;
                let fk = form_fk(&tbl, k, xq, &mut fm);
                let (qm, _) = berlekamp_frobenius_matrix(&fk, c.p, &mut fm);
                let part = ddf_degree_partition_via_q(&fk, &qm, c.p, &mut fm);
                assert_eq!(part.iter().filter(|&&d| d == 1).count(), 1);
                if let Some(ref p0) = prev_part {
                    assert_eq!(p0, &part);
                } else {
                    prev_part = Some(part);
                }
            }
        }
    }

    #[test]
    fn test_e2e_solvers_exact() {
        let mut rng = SplitMix64::new(5151);
        let c = &generate_prime_order_curves(12, 1, &mut rng)[0];
        let tbl = build_mult_polys(c, 5);
        let k_secret = 1234 % (c.order - 1) + 1;
        let q = c.mul(k_secret, c.g);

        let r1 = solve_rho_w16_neg(c, q, 101, |pt, _| match pt {
            Point::Inf => 0,
            Point::Aff(x, _) => (x as usize) & 15,
        });
        assert_eq!(r1.recovered_k, k_secret);

        let r2 = solve_rho_w16_neg(c, q, 202, |pt, fm| match pt {
            Point::Inf => 0,
            Point::Aff(x, _) => {
                let fk = form_fk(&tbl, 3, x, fm);
                let (qm, tr) = berlekamp_frobenius_matrix(&fk, c.p, fm);
                let dim = berlekamp_kernel_basis(&qm, c.p, fm).len() as u64;
                ((dim ^ tr ^ x) as usize) & 15
            }
        });
        assert_eq!(r2.recovered_k, k_secret);
        let fmul_per_step_1 = r1.fmuls as f64 / r1.steps.max(1) as f64;
        let fmul_per_step_2 = r2.fmuls as f64 / r2.steps.max(1) as f64;
        assert!(fmul_per_step_2 > 50.0 * fmul_per_step_1);

        let (k_scan, _, _) = divpoly_sequential_cz_scan(c, &tbl, q, &mut rng);
        assert_eq!(k_scan, k_secret);
    }
}
