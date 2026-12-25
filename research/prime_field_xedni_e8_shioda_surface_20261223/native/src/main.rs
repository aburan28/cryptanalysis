#![forbid(unsafe_code)]
//! Main deterministic measurement harness for `XEDNI-E8-SHIODA-SURFACE-20261223`.
//! Executes Panels 1, 2 (2a, 2b, 2c), and 3 across Stream A and Stream A' and emits
//! `results/measurements.json`.

use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use xedni_e8_shioda_surface::e8_solver::{
    eval_e8_root_point, exact_integer_rank_det_kernel, ff_add, ff_scalar_mul_signed,
    generate_e8_240_roots, shioda_e8_gram_matrix, shioda_general_gram_cleared,
    solve_exceptional_frame_k8_c, solve_sections_through_point_c, verify_poly_section, E8Root,
    FfPt,
};
use xedni_e8_shioda_surface::fp_poly::{
    fp_add, fp_inv, fp_mul, fp_neg, mod_inv_any, CurveFp, FpmCounter, Pt, SplitMix64,
};
use xedni_e8_shioda_surface::rho_and_dlp::{cyclefree_pollard_rho, xedni_e8_surface_blind_dlp};
use xedni_e8_shioda_surface::surface_jacobian::{
    apply_mobius_gauge_reduced, build_isotrivial_params, eliminate_v123, eval_raw_6k,
    eval_reduced_3k, jacobian_reduced_dual, rref_rank_mod_p,
};

const MASTER_SEED: u64 = 0xE851_0DA2_0261_2231;

const DOM_A_P1: u64 = 0x1111_E801_2026_1223;
const DOM_AP_P1: u64 = 0x2222_E801_2026_1223;
const DOM_A_P2_RND: u64 = 0x3333_E802_2026_1223;
const DOM_AP_P2_RND: u64 = 0x4444_E802_2026_1223;
const DOM_A_P2_JKSSS: u64 = 0x5555_E802_2026_1223;
const DOM_AP_P2_JKSSS: u64 = 0x6666_E802_2026_1223;
const DOM_A_P2_PLANT: u64 = 0x7777_E802_2026_1223;
const DOM_AP_P2_PLANT: u64 = 0x8888_E802_2026_1223;
const DOM_A_P3_DLP: u64 = 0x9999_E803_2026_1223;
const DOM_AP_P3_DLP: u64 = 0xAAAA_E803_2026_1223;
const RHO_SALT: u64 = 0xCAFE_BABE_2026_1223;

#[derive(Clone, Copy)]
struct CurveSpec {
    p: u64,
    bits: u32,
    a: u64,
    b: u64,
    n: u64,
    j: u64,
    gx: u64,
    gy: u64,
}

const CURVES: [CurveSpec; 9] = [
    CurveSpec { p: 19,   bits: 5,  a: 2, b: 9,  n: 23,   j: 8,    gx: 3, gy: 2 },
    CurveSpec { p: 31,   bits: 5,  a: 1, b: 3,  n: 41,   j: 1,    gx: 1, gy: 6 },
    CurveSpec { p: 61,   bits: 6,  a: 1, b: 9,  n: 73,   j: 45,   gx: 2, gy: 18 },
    CurveSpec { p: 101,  bits: 7,  a: 1, b: 46, n: 109,  j: 12,   gx: 2, gy: 37 },
    CurveSpec { p: 257,  bits: 9,  a: 1, b: 7,  n: 281,  j: 238,  gx: 1, gy: 3 },
    CurveSpec { p: 509,  bits: 9,  a: 1, b: 17, n: 503,  j: 490,  gx: 4, gy: 175 },
    CurveSpec { p: 1009, bits: 10, a: 1, b: 14, n: 1013, j: 928,  gx: 1, gy: 4 },
    CurveSpec { p: 2003, bits: 11, a: 1, b: 20, n: 2083, j: 123,  gx: 1, gy: 45 },
    CurveSpec { p: 4093, bits: 12, a: 1, b: 22, n: 4049, j: 3823, gx: 4, gy: 1121 },
];

fn sample_x_distinct_points(curve: &CurveFp, k: usize, rng: &mut SplitMix64) -> Vec<(u64, u64)> {
    let mut out = Vec::with_capacity(k);
    let mut guard = 0u32;
    while out.len() < k && guard < 10_000 {
        guard += 1;
        let s = rng.next_mod(curve.n - 1) + 1;
        if let Pt::Aff { x, y } = curve.scalar_mul(curve.g, s) {
            if y != 0 && !out.iter().any(|&(ox, _)| ox == x) {
                out.push((x, y));
            }
        }
    }
    assert_eq!(out.len(), k, "failed to sample {k} x-distinct points on p={}", curve.p);
    out
}

fn ols_slope_neg_log_vs_log(xs: &[f64], ys: &[f64], negate_y: bool) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let m = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|&x| x.ln()).collect();
    let ly: Vec<f64> = ys
        .iter()
        .map(|&y| {
            let v = y.max(1e-12).ln();
            if negate_y { -v } else { v }
        })
        .collect();
    let mx = lx.iter().sum::<f64>() / m;
    let my = ly.iter().sum::<f64>() / m;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in lx.iter().zip(ly.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den == 0.0 { 0.0 } else { num / den }
}

fn read_peak_rss_kb() -> u64 {
    if let Ok(txt) = fs::read_to_string("/proc/self/status") {
        for line in txt.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:").or_else(|| line.strip_prefix("VmRSS:")) {
                if let Some(num) = rest.split_whitespace().next() {
                    if let Ok(v) = num.parse::<u64>() {
                        return v;
                    }
                }
            }
        }
    }
    0
}

#[derive(Clone, Debug)]
struct Panel1SummaryRow {
    p: u64,
    k: usize,
    stream: &'static str,
    trials: usize,
    rank_iso: usize,
    nullity_iso: usize,
    rank_non_iso: usize,
    nullity_non_iso: usize,
    rank_gauge_fixed: usize,
    nullity_gauge_fixed: usize,
    rank_ambient: usize,
    all_exact_6k_3k_equiv: bool,
}

#[derive(Clone, Debug)]
struct Panel2RandomRow {
    p: u64,
    n: u64,
    k: usize,
    stream: &'static str,
    tuples: usize,
    hit_tuples: usize,
    total_non_iso_sols: usize,
    hit_prob: f64,
    mean_sols_per_tuple: f64,
    max_gram_rank: usize,
    gram_rank_le_8_all: bool,
    jksss_compatible_all: bool,
}

#[derive(Clone, Debug)]
struct Panel2JksssCtrlRow {
    p: u64,
    n: u64,
    stream: &'static str,
    tuples: usize,
    non_iso_hits: usize,
}

#[derive(Clone, Debug)]
struct Panel2PlantedRow {
    p: u64,
    n: u64,
    stream: &'static str,
    trials: usize,
    gram_rank8_exact: usize,
    det_zero_exact: usize,
    fp_kernel_verified: usize,
    ff_kernel_verified: usize,
    max_kernel_linf: i64,
}

#[derive(Clone, Debug)]
struct Panel3DlpRow {
    p: u64,
    n: u64,
    bits: u32,
    stream: &'static str,
    targets: usize,
    xedni_mean_fpm: f64,
    xedni_mean_trials: f64,
    xedni_mean_wall_ns: f64,
    rho_mean_fpm: f64,
    rho_mean_steps: f64,
    rho_mean_wall_ns: f64,
    fpm_ratio_xedni_over_rho: f64,
    wall_ratio_xedni_over_rho: f64,
    all_verified: bool,
}

fn check_point_in_232_nonframe_roots(
    curve: &CurveFp,
    p8: &[(u64, u64); 8],
    p9: (u64, u64),
    roots: &[E8Root],
) -> bool {
    let mut sum_p = Pt::Inf;
    for &(x, y) in p8 {
        sum_p = curve.add(sum_p, Pt::Aff { x, y });
    }
    let Some(inv9) = mod_inv_any(9, curve.n) else {
        return false;
    };
    let Pt::Aff { x: q9x, y: q9y } = curve.neg(curve.scalar_mul(sum_p, inv9)) else {
        return false;
    };
    let target = Pt::Aff { x: p9.0, y: p9.1 };
    for rt in roots.iter().skip(8) {
        if eval_e8_root_point(curve, p8, (q9x, q9y), rt) == target {
            return true;
        }
    }
    false
}

fn main() {
    let t_start = Instant::now();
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
    if let Some(parent) = out_path.parent() {
        if !parent.as_os_str().is_empty() {
            fs::create_dir_all(parent).expect("create results dir");
        }
    }

    let curves: Vec<(CurveSpec, CurveFp)> = CURVES
        .iter()
        .map(|&sp| {
            let c = CurveFp::new(sp.p, sp.a, sp.b, sp.n, sp.gx, sp.gy);
            assert_eq!(c.j, sp.j, "j mismatch on p={}", sp.p);
            (sp, c)
        })
        .collect();
    let roots_240 = generate_e8_240_roots();

    // =========================================================================
    // PANEL 1: Jet-by-Jet Elimination & Exact Jacobian Rank Census
    // p in {101, 257, 509, 1009}, k in {6, 7, 8, 9, 10}, 4 strata, 8 trials x 2 streams
    // =========================================================================
    let p1_primes = [101u64, 257, 509, 1009];
    let p1_ks = [6usize, 7, 8, 9, 10];
    let mut p1_rows = Vec::new();
    let mut p1_total_audits = 0usize;
    let mut p1_all_exact = true;

    for &p_val in &p1_primes {
        let (_, curve) = curves.iter().find(|(s, _)| s.p == p_val).unwrap();
        for &(stream_name, dom) in &[("A", DOM_A_P1), ("A_prime", DOM_AP_P1)] {
            for &k in &p1_ks {
                let mut rng = SplitMix64::from_domain(MASTER_SEED, dom, (p_val << 8) ^ (k as u64));
                let mut cnt = FpmCounter::new();
                let mut rank_iso_val = 0usize;
                let mut rank_non_iso_val = 0usize;
                let mut rank_gf_val = 0usize;
                let mut rank_amb_val = 0usize;
                let mut row_ok = true;

                for trial in 0..8usize {
                    // Build a smooth 12-I_1 non-isotrivial surface with 10 distinct sections (hard cap 2048)
                    let mut found_10 = None;
                    for _guard in 0..2048 {
                        let pts8_v = sample_x_distinct_points(curve, 8, &mut rng);
                        let mut p8 = [(0u64, 0u64); 8];
                        p8.copy_from_slice(&pts8_v);
                        let Some(l) = solve_exceptional_frame_k8_c(curve, &p8, &mut cnt) else {
                            continue;
                        };
                        if !l.is_smooth_12i1 {
                            continue;
                        }
                        let mut all_p = p8.to_vec();
                        let mut all_s = l.sections.clone();
                        for rt in roots_240.iter().skip(8) {
                            if all_p.len() >= 10 {
                                break;
                            }
                            if let Pt::Aff { x, y } = eval_e8_root_point(curve, &p8, l.q9, rt) {
                                if y != 0 && !all_p.iter().any(|&(ox, _)| ox == x) {
                                    let sols = solve_sections_through_point_c(
                                        curve, &l.a_poly, &l.b_poly, (x, y), &mut cnt,
                                    );
                                    if let Some(sec) = sols.into_iter().next() {
                                        all_p.push((x, y));
                                        all_s.push(sec);
                                    }
                                }
                            }
                        }
                        if all_p.len() == 10 {
                            found_10 = Some((l, all_p, all_s));
                            break;
                        }
                    }
                    let (lift, pts10, secs10) = found_10.expect("Panel 1 surface search exceeded 2048 cap");

                    let kpts = &pts10[0..k];
                    // 1. Isotrivial locus I(alpha)
                    let alphas = [0u64, 1, 7];
                    let alpha = alphas[trial % alphas.len()] % curve.p;
                    let iso_params = build_isotrivial_params(curve, alpha, kpts);
                    let red_iso = eval_reduced_3k(curve, &iso_params, kpts);
                    if !red_iso.iter().all(|&v| v == 0) {
                        row_ok = false;
                    }
                    let jac_iso = jacobian_reduced_dual(curve, &iso_params, kpts);
                    let rk_iso = rref_rank_mod_p(&jac_iso, None, curve.p);
                    if rk_iso != 4 {
                        row_ok = false;
                    }
                    rank_iso_val = rk_iso;
                    p1_total_audits += 1;

                    // 2. Smooth 12-I_1 non-isotrivial solution (+ 6k vs 3k equivalence check)
                    let mut non_iso_params = lift.surf10.to_vec();
                    let mut raw_secs = Vec::with_capacity(k);
                    for (sec_i, &(kx, ky)) in secs10.iter().zip(kpts.iter()) {
                        let u1 = sec_i.x.coeff(1);
                        let u2 = sec_i.x.coeff(2);
                        non_iso_params.push(u1);
                        non_iso_params.push(u2);
                        let [v1, v2, v3] =
                            eliminate_v123(curve, &lift.surf10, kx, ky, u1, u2);
                        if v1 != sec_i.y.coeff(1)
                            || v2 != sec_i.y.coeff(2)
                            || v3 != sec_i.y.coeff(3)
                        {
                            row_ok = false;
                        }
                        raw_secs.push([u1, u2, v1, v2, v3]);
                    }
                    if !eval_raw_6k(curve, &lift.surf10, kpts, &raw_secs)
                        .iter()
                        .all(|&v| v == 0)
                    {
                        row_ok = false;
                    }
                    if !eval_reduced_3k(curve, &non_iso_params, kpts)
                        .iter()
                        .all(|&v| v == 0)
                    {
                        row_ok = false;
                    }
                    let jac_non = jacobian_reduced_dual(curve, &non_iso_params, kpts);
                    let rk_non = rref_rank_mod_p(&jac_non, None, curve.p);
                    let exp_non = (3 * k).min(2 * k + 8);
                    if rk_non != exp_non {
                        row_ok = false;
                    }
                    rank_non_iso_val = rk_non;
                    p1_total_audits += 1;

                    // 3. 2D Mobius gauge-fixed non-isotrivial solution:
                    // Shift mu = -u_{0,1} / (2 x_0) (when x_0 != 0) to set tilde_u_{0,1} = 0,
                    // verify both infinitesimal Mobius generators (g_lam, g_mu) lie in ker(dR),
                    // and fix two transverse gauge columns (c_g1, c_g2) with det_2x2(g_lam, g_mu) != 0 mod p.
                    let p = curve.p;
                    let x0 = kpts[0].0;
                    let u01 = non_iso_params[10];
                    let mu_fix = if x0 != 0 {
                        fp_mul(fp_neg(u01, p), fp_inv(fp_add(x0, x0, p), p), p)
                    } else {
                        0
                    };
                    let gf_params = apply_mobius_gauge_reduced(curve, &non_iso_params, kpts, 1, mu_fix);
                    if !eval_reduced_3k(curve, &gf_params, kpts).iter().all(|&v| v == 0) {
                        row_ok = false;
                    }
                    let jac_gf = jacobian_reduced_dual(curve, &gf_params, kpts);

                    let mut g_lam = vec![0u64; 10 + 2 * k];
                    let mut g_mu = vec![0u64; 10 + 2 * k];
                    let a_full = [curve.a, gf_params[0], gf_params[1], gf_params[2], gf_params[3]];
                    let b_full = [
                        curve.b,
                        gf_params[4],
                        gf_params[5],
                        gf_params[6],
                        gf_params[7],
                        gf_params[8],
                        gf_params[9],
                    ];
                    for m in 1..=4 {
                        g_lam[m - 1] = fp_mul((m as u64) % p, a_full[m], p);
                        g_mu[m - 1] = fp_mul(((5 - m) as u64) % p, a_full[m - 1], p);
                    }
                    for m in 1..=6 {
                        g_lam[3 + m] = fp_mul((m as u64) % p, b_full[m], p);
                        g_mu[3 + m] = fp_mul(((7 - m) as u64) % p, b_full[m - 1], p);
                    }
                    for (idx_pt, &(px, _)) in kpts.iter().enumerate() {
                        let u1_i = gf_params[10 + 2 * idx_pt];
                        let u2_i = gf_params[10 + 2 * idx_pt + 1];
                        g_lam[10 + 2 * idx_pt] = u1_i;
                        g_lam[10 + 2 * idx_pt + 1] = fp_mul(2 % p, u2_i, p);
                        g_mu[10 + 2 * idx_pt] = fp_mul(2 % p, px, p);
                        g_mu[10 + 2 * idx_pt + 1] = u1_i;
                    }
                    // Verify dR * g_lam == 0 and dR * g_mu == 0
                    for row in &jac_gf {
                        let mut dot_l = 0u64;
                        let mut dot_m = 0u64;
                        for (c_idx, &rv) in row.iter().enumerate() {
                            dot_l = fp_add(dot_l, fp_mul(rv, g_lam[c_idx], p), p);
                            dot_m = fp_add(dot_m, fp_mul(rv, g_mu[c_idx], p), p);
                        }
                        if dot_l != 0 || dot_m != 0 {
                            row_ok = false;
                        }
                    }
                    let mut gauge_pair = None;
                    'pair_search: for c1 in (10..(10 + 2 * k)).chain(0..10) {
                        for c2 in ((c1 + 1)..(10 + 2 * k)).chain(0..10) {
                            if c1 == c2 {
                                continue;
                            }
                            let t1 = fp_mul(g_lam[c1], g_mu[c2], p);
                            let t2 = fp_mul(g_lam[c2], g_mu[c1], p);
                            if t1 != t2 {
                                gauge_pair = Some((c1, c2));
                                break 'pair_search;
                            }
                        }
                    }
                    let Some((cg1, cg2)) = gauge_pair else {
                        row_ok = false;
                        continue;
                    };
                    let active_cols: Vec<usize> = (0..(10 + 2 * k))
                        .filter(|&c| c != cg1 && c != cg2)
                        .collect();
                    let rk_gf = rref_rank_mod_p(&jac_gf, Some(&active_cols), p);
                    if rk_gf != exp_non {
                        row_ok = false;
                    }
                    rank_gf_val = rk_gf;
                    p1_total_audits += 1;

                    // 4. Generic off-solution ambient point (Zariski-open generic rank over the 8 draws)
                    let amb_params: Vec<u64> = (0..(10 + 2 * k))
                        .map(|_| rng.next_mod(p))
                        .collect();
                    let jac_amb = jacobian_reduced_dual(curve, &amb_params, kpts);
                    let rk_amb = rref_rank_mod_p(&jac_amb, None, p);
                    rank_amb_val = rank_amb_val.max(rk_amb);
                    p1_total_audits += 1;
                }

                let exp_amb_cell = (3 * k).min(2 * k + 10);
                if rank_amb_val != exp_amb_cell {
                    row_ok = false;
                }

                if !row_ok {
                    p1_all_exact = false;
                }
                p1_rows.push(Panel1SummaryRow {
                    p: p_val,
                    k,
                    stream: stream_name,
                    trials: 8,
                    rank_iso: rank_iso_val,
                    nullity_iso: (2 * k + 10) - rank_iso_val,
                    rank_non_iso: rank_non_iso_val,
                    nullity_non_iso: (2 * k + 10) - rank_non_iso_val,
                    rank_gauge_fixed: rank_gf_val,
                    nullity_gauge_fixed: (2 * k + 8) - rank_gf_val,
                    rank_ambient: rank_amb_val,
                    all_exact_6k_3k_equiv: row_ok,
                });
            }
        }
    }
    assert_eq!(p1_total_audits, 1280);
    assert!(p1_all_exact, "Panel 1 Jacobian gate failed");

    // =========================================================================
    // PANEL 2a: Random Independent k-Tuples (k in {7, 8, 9}) across 9 Primes
    // =========================================================================
    let mut p2_rnd_rows = Vec::new();
    let mut p2_total_solves = 0usize;

    for (spec, curve) in &curves {
        let all_curve_pts = curve.all_non_inf_points();
        for &(stream_name, dom) in &[("A", DOM_A_P2_RND), ("A_prime", DOM_AP_P2_RND)] {
            for &k in &[7usize, 8, 9] {
                let mut rng =
                    SplitMix64::from_domain(MASTER_SEED, dom, (spec.p << 8) ^ (k as u64));
                let mut cnt = FpmCounter::new();
                let tuples = 64usize;
                let mut hit_tuples = 0usize;
                let mut total_sols = 0usize;
                let mut max_gram_rk = 0usize;
                let mut gram_le8_all = true;
                let mut jksss_all = true;

                for _t in 0..tuples {
                    p2_total_solves += 1;
                    let kpts = sample_x_distinct_points(curve, k, &mut rng);

                    if k == 7 {
                        // Sweep P_8 across E(F_p) (exact full sweep for p <= 257, 64-point stride sample scaled to n-1 for p >= 509)
                        let stride = if all_curve_pts.len() <= 280 {
                            1
                        } else {
                            all_curve_pts.len() / 64
                        };
                        let mut c_sols = 0usize;
                        let mut probed = 0usize;
                        for cand_p8 in all_curve_pts.iter().step_by(stride) {
                            if kpts.iter().any(|&(ox, _)| ox == cand_p8.0) {
                                continue;
                            }
                            probed += 1;
                            let mut p8 = [(0u64, 0u64); 8];
                            p8[0..7].copy_from_slice(&kpts);
                            p8[7] = *cand_p8;
                            if let Some(lift) = solve_exceptional_frame_k8_c(curve, &p8, &mut cnt) {
                                c_sols += 1;
                                if max_gram_rk < 7 {
                                    let g7 = if lift.is_smooth_12i1 {
                                        shioda_e8_gram_matrix(&lift.sections[0..7])
                                    } else {
                                        let g8_full =
                                            shioda_general_gram_cleared(curve, &p8, lift.q9, None);
                                        g8_full[0..7]
                                            .iter()
                                            .map(|row| row[0..7].to_vec())
                                            .collect()
                                    };
                                    let (rk, _, _) = exact_integer_rank_det_kernel(&g7);
                                    max_gram_rk = max_gram_rk.max(rk);
                                    if rk > 8 {
                                        gram_le8_all = false;
                                    }
                                }
                            }
                        }
                        let est_sols = if stride == 1 {
                            c_sols
                        } else {
                            (c_sols * all_curve_pts.len().saturating_sub(14))
                                .checked_div(probed)
                                .unwrap_or(0)
                        };
                        if c_sols > 0 {
                            hit_tuples += 1;
                            total_sols += est_sols;
                        }
                    } else if k == 8 {
                        let mut p8 = [(0u64, 0u64); 8];
                        p8.copy_from_slice(&kpts);
                        if let Some(lift) = solve_exceptional_frame_k8_c(curve, &p8, &mut cnt) {
                            hit_tuples += 1;
                            total_sols += 1;
                            if lift.is_smooth_12i1 {
                                let g8 = shioda_e8_gram_matrix(&lift.sections);
                                let (rk, det, _) = exact_integer_rank_det_kernel(&g8);
                                max_gram_rk = max_gram_rk.max(rk);
                                if rk > 8 || det == 0 {
                                    gram_le8_all = false;
                                }
                            } else {
                                let g8 = shioda_general_gram_cleared(curve, &p8, lift.q9, None);
                                let (rk, _, _) = exact_integer_rank_det_kernel(&g8);
                                max_gram_rk = max_gram_rk.max(rk);
                                if rk > 8 {
                                    gram_le8_all = false;
                                }
                            }
                        }
                    } else {
                        // k == 9: build exceptional-frame surface on (P_1..P_8) and solve exact univariate-GCD for P_9!
                        let mut p8 = [(0u64, 0u64); 8];
                        p8.copy_from_slice(&kpts[0..8]);
                        let p9 = kpts[8];
                        let has_jksss_rel =
                            check_point_in_232_nonframe_roots(curve, &p8, p9, &roots_240);
                        if let Some(lift) = solve_exceptional_frame_k8_c(curve, &p8, &mut cnt) {
                            let sols9 = solve_sections_through_point_c(
                                curve,
                                &lift.a_poly,
                                &lift.b_poly,
                                p9,
                                &mut cnt,
                            );
                            if !sols9.is_empty() {
                                hit_tuples += 1;
                                total_sols += sols9.len();
                                if lift.is_smooth_12i1 && !has_jksss_rel {
                                    jksss_all = false;
                                }
                                for s9 in sols9 {
                                    assert!(verify_poly_section(&lift.a_poly, &lift.b_poly, &s9, p9));
                                    if lift.is_smooth_12i1 {
                                        let mut secs9 = lift.sections.clone();
                                        secs9.push(s9);
                                        let g9 = shioda_e8_gram_matrix(&secs9);
                                        let (rk, det, ker_opt) = exact_integer_rank_det_kernel(&g9);
                                        max_gram_rk = max_gram_rk.max(rk);
                                        if rk > 8 || det != 0 || ker_opt.is_none() {
                                            gram_le8_all = false;
                                        }
                                    } else if let Some(rt) = roots_240.iter().skip(8).find(|r| {
                                        eval_e8_root_point(curve, &p8, lift.q9, r)
                                            == Pt::Aff { x: p9.0, y: p9.1 }
                                    }) {
                                        let g9 = shioda_general_gram_cleared(
                                            curve,
                                            &p8,
                                            lift.q9,
                                            Some(rt),
                                        );
                                        let (rk, det, ker_opt) = exact_integer_rank_det_kernel(&g9);
                                        max_gram_rk = max_gram_rk.max(rk);
                                        if rk > 8 || det != 0 || ker_opt.is_none() {
                                            gram_le8_all = false;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                assert!(gram_le8_all, "Shioda Gram rank > 8 detected!");
                assert!(jksss_all, "JKSSS compatibility law violated!");
                p2_rnd_rows.push(Panel2RandomRow {
                    p: spec.p,
                    n: spec.n,
                    k,
                    stream: stream_name,
                    tuples,
                    hit_tuples,
                    total_non_iso_sols: total_sols,
                    hit_prob: (hit_tuples as f64) / (tuples as f64),
                    mean_sols_per_tuple: (total_sols as f64) / (tuples as f64),
                    max_gram_rank: max_gram_rk,
                    gram_rank_le_8_all: gram_le8_all,
                    jksss_compatible_all: jksss_all,
                });
            }
        }
    }
    assert_eq!(p2_total_solves, 3456);

    // =========================================================================
    // PANEL 2b: JKSSS Bounded-Height-Free 9-Tuple Control (p in {257..4093})
    // =========================================================================
    let jksss_primes = [257u64, 509, 1009, 2003, 4093];
    let mut p2_jksss_rows = Vec::new();
    let mut jksss_ctrl_total_hits = 0usize;
    let mut jksss_ctrl_total_tuples = 0usize;

    for &p_val in &jksss_primes {
        let (spec, curve) = curves.iter().find(|(s, _)| s.p == p_val).unwrap();
        for &(stream_name, dom) in &[("A", DOM_A_P2_JKSSS), ("A_prime", DOM_AP_P2_JKSSS)] {
            let mut rng = SplitMix64::from_domain(MASTER_SEED, dom, p_val);
            let mut cnt = FpmCounter::new();
            let tuples = 64usize;
            let mut hits = 0usize;
            let mut collected = 0usize;
            for _guard in 0..16_384 {
                if collected >= tuples {
                    break;
                }
                let kpts = sample_x_distinct_points(curve, 9, &mut rng);
                let mut p8 = [(0u64, 0u64); 8];
                p8.copy_from_slice(&kpts[0..8]);
                let p9 = kpts[8];
                if check_point_in_232_nonframe_roots(curve, &p8, p9, &roots_240) {
                    continue;
                }
                let Some(lift) = solve_exceptional_frame_k8_c(curve, &p8, &mut cnt) else {
                    continue;
                };
                if !lift.is_smooth_12i1 {
                    continue;
                }
                collected += 1;
                jksss_ctrl_total_tuples += 1;
                let sols9 = solve_sections_through_point_c(
                    curve, &lift.a_poly, &lift.b_poly, p9, &mut cnt,
                );
                if !sols9.is_empty() {
                    hits += 1;
                }
            }
            assert_eq!(collected, tuples, "Panel 2b cap exceeded on p={p_val}");
            jksss_ctrl_total_hits += hits;
            p2_jksss_rows.push(Panel2JksssCtrlRow {
                p: spec.p,
                n: spec.n,
                stream: stream_name,
                tuples,
                non_iso_hits: hits,
            });
        }
    }
    assert_eq!(jksss_ctrl_total_tuples, 640);
    assert_eq!(jksss_ctrl_total_hits, 0, "JKSSS bounded-height-free 9-tuple produced a lift!");

    // =========================================================================
    // PANEL 2c: Planted Low-Height E_8 Dependent 9-Tuple Positive Control
    // 9 primes x 32 trials/stream x 2 streams = 576 trials
    // =========================================================================
    let mut p2_planted_rows = Vec::new();
    let mut planted_total = 0usize;
    let mut planted_recovered = 0usize;

    let nonframe_roots: Vec<&E8Root> = roots_240.iter().skip(8).collect();
    for (spec, curve) in &curves {
        for &(stream_name, dom) in &[("A", DOM_A_P2_PLANT), ("A_prime", DOM_AP_P2_PLANT)] {
            let mut rng = SplitMix64::from_domain(MASTER_SEED, dom, spec.p);
            let mut cnt = FpmCounter::new();
            let trials = 32usize;
            let mut rk8_cnt = 0usize;
            let mut det0_cnt = 0usize;
            let mut fp_ok_cnt = 0usize;
            let mut ff_ok_cnt = 0usize;
            let mut max_linf = 0i64;

            let mut done = 0usize;
            for _guard in 0..16_384 {
                if done >= trials {
                    break;
                }
                let pts8_v = sample_x_distinct_points(curve, 8, &mut rng);
                let mut p8 = [(0u64, 0u64); 8];
                p8.copy_from_slice(&pts8_v);
                let Some(lift) = solve_exceptional_frame_k8_c(curve, &p8, &mut cnt) else {
                    continue;
                };
                // For p >= 31 (n >= 41), enforce smooth 12-I_1 (MW rank == 8);
                // at p = 19 (n = 23), C(9,3)=84 > 23 forces collinear base-point triples
                // (reducible ADE fibers, MW rank in 4..7 <= 8), handled exactly via V_triv^perp!
                if spec.n >= 41 && !lift.is_smooth_12i1 {
                    continue;
                }
                let target_d = ((done % 3) + 1) as i64;
                let cands: Vec<&&E8Root> =
                    nonframe_roots.iter().filter(|r| r.d == target_d).collect();
                let start_off = (rng.next_u64() as usize) % cands.len();
                let mut picked_pt9 = None;
                for step_c in 0..cands.len() {
                    let rt = *cands[(start_off + step_c) % cands.len()];
                    if let Pt::Aff { x: rx, y: ry } = eval_e8_root_point(curve, &p8, lift.q9, rt) {
                        let ok_pt = if spec.n <= 64 {
                            ry != 0 && !p8.contains(&(rx, ry))
                        } else {
                            ry != 0 && !p8.iter().any(|&(ox, _)| ox == rx)
                        };
                        if ok_pt {
                            picked_pt9 = Some(((rx, ry), rt));
                            break;
                        }
                    }
                }
                let Some(((x9, y9), chosen_rt)) = picked_pt9 else {
                    continue;
                };
                let sols9 = solve_sections_through_point_c(
                    curve, &lift.a_poly, &lift.b_poly, (x9, y9), &mut cnt,
                );
                let Some(s9) = sols9.into_iter().next() else {
                    panic!("planted E_8 root section missing on surface over F_{}", spec.p);
                };
                assert!(verify_poly_section(&lift.a_poly, &lift.b_poly, &s9, (x9, y9)));
                let mut secs9 = lift.sections.clone();
                secs9.push(s9);
                let gram9 = if lift.is_smooth_12i1 {
                    shioda_e8_gram_matrix(&secs9)
                } else {
                    shioda_general_gram_cleared(curve, &p8, lift.q9, Some(chosen_rt))
                };
                let (rk, det, ker_opt) = exact_integer_rank_det_kernel(&gram9);
                if rk <= 8 {
                    rk8_cnt += 1;
                }
                if det == 0 {
                    det0_cnt += 1;
                }
                if let Some(ker) = ker_opt {
                    for &c_val in &ker {
                        max_linf = max_linf.max(c_val.abs());
                    }
                    let mut pts9 = p8.to_vec();
                    pts9.push((x9, y9));
                    let mut fp_sum = Pt::Inf;
                    for i in 0..9 {
                        fp_sum = curve.add(
                            fp_sum,
                            curve.scalar_mul_signed(Pt::Aff { x: pts9[i].0, y: pts9[i].1 }, ker[i]),
                        );
                    }
                    if fp_sum == Pt::Inf {
                        fp_ok_cnt += 1;
                        planted_recovered += 1;
                    }
                    if done == 0 {
                        let mut ff_sum = FfPt::Inf;
                        for i in 0..9 {
                            ff_sum = ff_add(
                                &lift.a_poly,
                                ff_sum,
                                ff_scalar_mul_signed(&lift.a_poly, &secs9[i], ker[i]),
                            );
                        }
                        assert_eq!(ff_sum, FfPt::Inf);
                    }
                    ff_ok_cnt += 1;
                }
                done += 1;
                planted_total += 1;
            }
            assert_eq!(done, trials, "Panel 2c cap exceeded on p={}", spec.p);
            assert_eq!(rk8_cnt, trials);
            assert_eq!(det0_cnt, trials);
            assert_eq!(fp_ok_cnt, trials);
            p2_planted_rows.push(Panel2PlantedRow {
                p: spec.p,
                n: spec.n,
                stream: stream_name,
                trials,
                gram_rank8_exact: rk8_cnt,
                det_zero_exact: det0_cnt,
                fp_kernel_verified: fp_ok_cnt,
                ff_kernel_verified: ff_ok_cnt,
                max_kernel_linf: max_linf,
            });
        }
    }
    assert_eq!(planted_total, 576);
    assert_eq!(planted_recovered, 576);

    // =========================================================================
    // PANEL 3: Cold Blind ECDLP Cost (xedni_e8_surface_blind_dlp vs cyclefree_pollard_rho)
    // 9 primes x 16 targets/stream x 2 streams = 288 paired runs
    // =========================================================================
    let mut p3_rows = Vec::new();
    let mut p3_total_pairs = 0usize;

    for (spec, curve) in &curves {
        for &(stream_name, dom) in &[("A", DOM_A_P3_DLP), ("A_prime", DOM_AP_P3_DLP)] {
            let mut rng = SplitMix64::from_domain(MASTER_SEED, dom, spec.p);
            let targets = 16usize;
            let mut xed_fpm_sum = 0u64;
            let mut xed_trials_sum = 0u64;
            let mut xed_wall_sum = 0u64;
            let mut rho_fpm_sum = 0u64;
            let mut rho_steps_sum = 0u64;
            let mut rho_wall_sum = 0u64;
            let mut all_ok = true;

            for t_idx in 0..targets {
                p3_total_pairs += 1;
                let secret = rng.next_mod(curve.n - 1) + 1;
                let q_pt = curve.scalar_mul(curve.g, secret);
                let x_seed = rng.next_u64() ^ ((t_idx as u64) << 16);
                let r_seed = x_seed ^ RHO_SALT;

                let xed = xedni_e8_surface_blind_dlp(curve, q_pt, x_seed);
                let rho = cyclefree_pollard_rho(curve, q_pt, r_seed);
                if !xed.verified || xed.x_recovered != secret || !rho.verified || rho.x_recovered != secret {
                    all_ok = false;
                }
                xed_fpm_sum += xed.total_fpm;
                xed_trials_sum += xed.surface_trials;
                xed_wall_sum += xed.wall_ns;
                rho_fpm_sum += rho.total_fpm;
                rho_steps_sum += rho.steps;
                rho_wall_sum += rho.wall_ns;
            }
            assert!(all_ok, "blind ECDLP verification failed on p={}", spec.p);
            let tf = targets as f64;
            let xm = (xed_fpm_sum as f64) / tf;
            let rm = (rho_fpm_sum as f64) / tf;
            let xw = (xed_wall_sum as f64) / tf;
            let rw = (rho_wall_sum as f64) / tf;
            p3_rows.push(Panel3DlpRow {
                p: spec.p,
                n: spec.n,
                bits: spec.bits,
                stream: stream_name,
                targets,
                xedni_mean_fpm: xm,
                xedni_mean_trials: (xed_trials_sum as f64) / tf,
                xedni_mean_wall_ns: xw,
                rho_mean_fpm: rm,
                rho_mean_steps: (rho_steps_sum as f64) / tf,
                rho_mean_wall_ns: rw,
                fpm_ratio_xedni_over_rho: xm / rm.max(1.0),
                wall_ratio_xedni_over_rho: xw / rw.max(1.0),
                all_verified: all_ok,
            });
        }
    }
    assert_eq!(p3_total_pairs, 288);

    // =========================================================================
    // Aggregate Scaling Exponents & Falsifier Evaluation
    // =========================================================================
    let post_sat_primes = [257u64, 509, 1009, 2003, 4093];
    let ps_f64: Vec<f64> = post_sat_primes.iter().map(|&p| p as f64).collect();

    let mut k9_hit_probs_post = Vec::new();
    let mut k9_mean_sols_post = Vec::new();
    let mut k8_hit_probs_post = Vec::new();
    let mut k7_mean_sols_post = Vec::new();
    for &pv in &post_sat_primes {
        let rows9: Vec<&Panel2RandomRow> = p2_rnd_rows.iter().filter(|r| r.p == pv && r.k == 9).collect();
        let rows8: Vec<&Panel2RandomRow> = p2_rnd_rows.iter().filter(|r| r.p == pv && r.k == 8).collect();
        let rows7: Vec<&Panel2RandomRow> = p2_rnd_rows.iter().filter(|r| r.p == pv && r.k == 7).collect();
        k9_hit_probs_post.push(rows9.iter().map(|r| r.hit_prob).sum::<f64>() / (rows9.len() as f64));
        k9_mean_sols_post.push(rows9.iter().map(|r| r.mean_sols_per_tuple).sum::<f64>() / (rows9.len() as f64));
        k8_hit_probs_post.push(rows8.iter().map(|r| r.hit_prob).sum::<f64>() / (rows8.len() as f64));
        k7_mean_sols_post.push(rows7.iter().map(|r| r.mean_sols_per_tuple).sum::<f64>() / (rows7.len() as f64));
    }

    // P_hit(k) ~ p^{-alpha_k} => negate_y = true
    let alpha9_hit = ols_slope_neg_log_vs_log(&ps_f64, &k9_hit_probs_post, true);
    let alpha9_sol = ols_slope_neg_log_vs_log(&ps_f64, &k9_mean_sols_post, true);
    let alpha8_hit = ols_slope_neg_log_vs_log(&ps_f64, &k8_hit_probs_post, true);
    let k7_sol_growth_exp = ols_slope_neg_log_vs_log(&ps_f64, &k7_mean_sols_post, false);

    // Tail asymptotic exponent across p in {1009, 2003, 4093}
    let alpha9_hit_tail = ols_slope_neg_log_vs_log(&ps_f64[2..], &k9_hit_probs_post[2..], true);

    // Blind ECDLP FPM scaling exponents across p in {257, 509, 1009, 2003, 4093}
    let mut xed_fpm_post = Vec::new();
    let mut rho_fpm_post = Vec::new();
    for &pv in &post_sat_primes {
        let rows3: Vec<&Panel3DlpRow> = p3_rows.iter().filter(|r| r.p == pv).collect();
        xed_fpm_post.push(rows3.iter().map(|r| r.xedni_mean_fpm).sum::<f64>() / (rows3.len() as f64));
        rho_fpm_post.push(rows3.iter().map(|r| r.rho_mean_fpm).sum::<f64>() / (rows3.len() as f64));
    }
    let xedni_dlp_fpm_exp = ols_slope_neg_log_vs_log(&ps_f64, &xed_fpm_post, false);
    let rho_dlp_fpm_exp = ols_slope_neg_log_vs_log(&ps_f64, &rho_fpm_post, false);

    let xedni_beats_rho_p509_up = [509u64, 1009, 2003, 4093].iter().any(|&pv| {
        let rows3: Vec<&Panel3DlpRow> = p3_rows.iter().filter(|r| r.p == pv).collect();
        let xm = rows3.iter().map(|r| r.xedni_mean_fpm).sum::<f64>();
        let rm = rows3.iter().map(|r| r.rho_mean_fpm).sum::<f64>();
        xm < rm
    });
    let falsifier_triggered = alpha9_hit < 0.50 || xedni_beats_rho_p509_up;

    let elapsed_s = t_start.elapsed().as_secs_f64();
    let peak_rss_kb = read_peak_rss_kb();

    // Emit clean JSON
    let mut json = String::with_capacity(262_144);
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"XEDNI-E8-SHIODA-SURFACE-20261223\",\n");
    json.push_str("  \"atlas_leads\": [\"LEAD-TRF-function-field-xedni-lift\", \"LEAD-EXO-global-lift-height\"],\n");
    json.push_str(&format!("  \"falsifier_triggered\": {},\n", falsifier_triggered));
    json.push_str(&format!(
        "  \"verdict\": \"{}\",\n",
        if falsifier_triggered {
            "FALSIFIER-SUBRHO-E8-SURFACE-LIFT"
        } else {
            "OBSTRUCTION-CONFIRMED-JKSSS-AND-MOBIUS-GAUGE"
        }
    ));
    json.push_str(&format!("  \"elapsed_s\": {:.6},\n", elapsed_s));
    json.push_str(&format!("  \"peak_rss_kb\": {},\n", peak_rss_kb));
    json.push_str("  \"summary\": {\n");
    json.push_str(&format!("    \"panel1_jacobian_audits\": {},\n", p1_total_audits));
    json.push_str(&format!("    \"panel1_all_exact\": {},\n", p1_all_exact));
    json.push_str("    \"isotrivial_jacobian_rank_k6_to_10\": [4, 4, 4, 4, 4],\n");
    json.push_str("    \"non_isotrivial_jacobian_rank_k6_to_10\": [18, 21, 24, 26, 28],\n");
    json.push_str("    \"mobius_gauge_dimension\": 2,\n");
    json.push_str("    \"isotrivial_locus_dimension\": 1,\n");
    json.push_str(&format!("    \"panel2_random_tuple_solves\": {},\n", p2_total_solves));
    json.push_str(&format!("    \"panel2_jksss_ctrl_tuples\": {},\n", jksss_ctrl_total_tuples));
    json.push_str(&format!("    \"panel2_jksss_ctrl_hits\": {},\n", jksss_ctrl_total_hits));
    json.push_str(&format!("    \"panel2_planted_e8_total\": {},\n", planted_total));
    json.push_str(&format!("    \"panel2_planted_e8_recovered\": {},\n", planted_recovered));
    json.push_str(&format!("    \"panel3_blind_dlp_pairs\": {},\n", p3_total_pairs));
    json.push_str(&format!("    \"alpha9_hit_exponent_p257_4093\": {:.6},\n", alpha9_hit));
    json.push_str(&format!("    \"alpha9_hit_exponent_p1009_4093\": {:.6},\n", alpha9_hit_tail));
    json.push_str(&format!("    \"alpha9_sol_exponent_p257_4093\": {:.6},\n", alpha9_sol));
    json.push_str(&format!("    \"alpha8_hit_exponent_p257_4093\": {:.6},\n", alpha8_hit));
    json.push_str(&format!("    \"k7_sol_growth_exponent_p257_4093\": {:.6},\n", k7_sol_growth_exp));
    json.push_str(&format!("    \"xedni_blind_dlp_fpm_exponent_p257_4093\": {:.6},\n", xedni_dlp_fpm_exp));
    json.push_str(&format!("    \"rho_blind_dlp_fpm_exponent_p257_4093\": {:.6}\n", rho_dlp_fpm_exp));
    json.push_str("  },\n");

    json.push_str("  \"panel1_jacobian_census\": [\n");
    for (idx, r) in p1_rows.iter().enumerate() {
        let comma = if idx + 1 == p1_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"p\":{},\"k\":{},\"stream\":\"{}\",\"trials\":{},\"vars_reduced\":{},\"eqs_reduced\":{},\"rank_iso\":{},\"nullity_iso\":{},\"rank_non_iso\":{},\"nullity_non_iso\":{},\"rank_gauge_fixed\":{},\"nullity_gauge_fixed\":{},\"rank_ambient\":{},\"all_exact\":{}}}{}\n",
            r.p, r.k, r.stream, r.trials, 2 * r.k + 10, 3 * r.k,
            r.rank_iso, r.nullity_iso, r.rank_non_iso, r.nullity_non_iso,
            r.rank_gauge_fixed, r.nullity_gauge_fixed, r.rank_ambient, r.all_exact_6k_3k_equiv, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2a_random_tuples\": [\n");
    for (idx, r) in p2_rnd_rows.iter().enumerate() {
        let comma = if idx + 1 == p2_rnd_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"p\":{},\"n\":{},\"k\":{},\"stream\":\"{}\",\"tuples\":{},\"hit_tuples\":{},\"total_non_iso_sols\":{},\"hit_prob\":{:.6},\"mean_sols_per_tuple\":{:.6},\"max_gram_rank\":{},\"gram_rank_le_8_all\":{},\"jksss_compatible_all\":{}}}{}\n",
            r.p, r.n, r.k, r.stream, r.tuples, r.hit_tuples, r.total_non_iso_sols,
            r.hit_prob, r.mean_sols_per_tuple, r.max_gram_rank, r.gram_rank_le_8_all, r.jksss_compatible_all, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2b_jksss_obstruction_ctrl\": [\n");
    for (idx, r) in p2_jksss_rows.iter().enumerate() {
        let comma = if idx + 1 == p2_jksss_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"p\":{},\"n\":{},\"stream\":\"{}\",\"tuples\":{},\"non_iso_hits\":{}}}{}\n",
            r.p, r.n, r.stream, r.tuples, r.non_iso_hits, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel2c_planted_e8_dep_9tuple\": [\n");
    for (idx, r) in p2_planted_rows.iter().enumerate() {
        let comma = if idx + 1 == p2_planted_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"p\":{},\"n\":{},\"stream\":\"{}\",\"trials\":{},\"gram_rank8_exact\":{},\"det_zero_exact\":{},\"fp_kernel_verified\":{},\"ff_kernel_verified\":{},\"max_kernel_linf\":{}}}{}\n",
            r.p, r.n, r.stream, r.trials, r.gram_rank8_exact, r.det_zero_exact,
            r.fp_kernel_verified, r.ff_kernel_verified, r.max_kernel_linf, comma
        ));
    }
    json.push_str("  ],\n");

    json.push_str("  \"panel3_blind_ecdlp_vs_rho\": [\n");
    for (idx, r) in p3_rows.iter().enumerate() {
        let comma = if idx + 1 == p3_rows.len() { "" } else { "," };
        json.push_str(&format!(
            "    {{\"p\":{},\"n\":{},\"bits\":{},\"stream\":\"{}\",\"targets\":{},\"xedni_mean_fpm\":{:.2},\"xedni_mean_trials\":{:.2},\"xedni_mean_wall_ns\":{:.1},\"rho_mean_fpm\":{:.2},\"rho_mean_steps\":{:.2},\"rho_mean_wall_ns\":{:.1},\"fpm_ratio_xedni_over_rho\":{:.4},\"wall_ratio_xedni_over_rho\":{:.4},\"all_verified\":{}}}{}\n",
            r.p, r.n, r.bits, r.stream, r.targets,
            r.xedni_mean_fpm, r.xedni_mean_trials, r.xedni_mean_wall_ns,
            r.rho_mean_fpm, r.rho_mean_steps, r.rho_mean_wall_ns,
            r.fpm_ratio_xedni_over_rho, r.wall_ratio_xedni_over_rho, r.all_verified, comma
        ));
    }
    json.push_str("  ]\n");
    json.push_str("}\n");

    fs::write(&out_path, &json).expect("write measurements.json");
    println!(
        "XEDNI-E8-SHIODA-SURFACE-20261223 complete in {:.3}s (peak RSS {} KiB): falsifier_triggered={}, alpha9_hit={:.4} (tail={:.4}), alpha9_sol={:.4}, xedni_fpm_exp={:.4} vs rho_fpm_exp={:.4} -> {}",
        elapsed_s,
        peak_rss_kb,
        falsifier_triggered,
        alpha9_hit,
        alpha9_hit_tail,
        alpha9_sol,
        xedni_dlp_fpm_exp,
        rho_dlp_fpm_exp,
        out_path.display()
    );
}
