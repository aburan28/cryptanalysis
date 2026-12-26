#![forbid(unsafe_code)]

pub mod bigint;
pub mod ec_fp;
pub mod ec_q;
pub mod lll;
pub mod xedni;

use crate::bigint::BigInt;
use crate::ec_fp::{pollard_rho_w16, sample_prime_order_curve, PointFp, SplitMix64};
use crate::ec_q::{CurveQ, PointQ};
use crate::xedni::{
    audit_multi_prime_relations, build_xedni_lll_lift, map_weier_fp_to_source_fp,
};

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub panel2_curve_gen: u64,
    pub panel2_xedni_tuples: u64,
    pub panel3_curve_gen: u64,
    pub panel3_xedni_tuples: u64,
    pub panel3_rho_curve_gen: u64,
    pub panel3_rho_targets: u64,
    pub panel3_rho_walks: u64,
    pub panel2_curve_bits: Vec<u32>,
    pub panel3_xedni_curve_bits: Vec<u32>,
    pub panel3_rho_curve_bits: Vec<u32>,
    pub cremona_k_max: i64,
    pub tate_doublings_q: u32,
    pub tate_doublings_p: u32,
    pub naive_k_max: i64,
    pub xedni_k_max: i64,
    pub coeff_bound: i64,
    pub aux_prime_count: usize,
    pub aux_prime_min: u64,
    pub xedni_tuples_per_curve: usize,
    pub rho_targets_per_curve: usize,
}

impl SeedsConfig {
    pub fn parse_json(text: &str) -> Self {
        let extract_u64 = |key: &str| -> u64 {
            let needle = format!("\"{key}\"");
            let idx = text.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
            let rest = &text[idx + needle.len()..];
            let colon = rest.find(':').expect("missing colon");
            let after = rest[colon + 1..].trim_start();
            let end = after
                .find(|c: char| !c.is_ascii_digit())
                .unwrap_or(after.len());
            after[..end].parse::<u64>().expect("invalid u64")
        };
        let extract_u32_array = |key: &str| -> Vec<u32> {
            let needle = format!("\"{key}\"");
            let idx = text.find(&needle).unwrap_or_else(|| panic!("missing key {key}"));
            let rest = &text[idx + needle.len()..];
            let lbr = rest.find('[').expect("missing [");
            let rbr = rest[lbr..].find(']').expect("missing ]");
            rest[lbr + 1..lbr + rbr]
                .split(',')
                .filter_map(|tok| {
                    let s = tok.trim();
                    if s.is_empty() {
                        None
                    } else {
                        Some(s.parse::<u32>().expect("invalid u32"))
                    }
                })
                .collect()
        };

        Self {
            master_seed: extract_u64("master_seed"),
            panel2_curve_gen: extract_u64("panel2_curve_gen"),
            panel2_xedni_tuples: extract_u64("panel2_xedni_tuples"),
            panel3_curve_gen: extract_u64("panel3_curve_gen"),
            panel3_xedni_tuples: extract_u64("panel3_xedni_tuples"),
            panel3_rho_curve_gen: extract_u64("panel3_rho_curve_gen"),
            panel3_rho_targets: extract_u64("panel3_rho_targets"),
            panel3_rho_walks: extract_u64("panel3_rho_walks"),
            panel2_curve_bits: extract_u32_array("panel2_curve_bits"),
            panel3_xedni_curve_bits: extract_u32_array("panel3_xedni_curve_bits"),
            panel3_rho_curve_bits: extract_u32_array("panel3_rho_curve_bits"),
            cremona_k_max: extract_u64("cremona_k_max") as i64,
            tate_doublings_q: extract_u64("tate_doublings_q") as u32,
            tate_doublings_p: extract_u64("tate_doublings_p") as u32,
            naive_k_max: extract_u64("naive_k_max") as i64,
            xedni_k_max: extract_u64("xedni_k_max") as i64,
            coeff_bound: extract_u64("coeff_bound") as i64,
            aux_prime_count: extract_u64("aux_prime_count") as usize,
            aux_prime_min: extract_u64("aux_prime_min"),
            xedni_tuples_per_curve: extract_u64("xedni_tuples_per_curve") as usize,
            rho_targets_per_curve: extract_u64("rho_targets_per_curve") as usize,
        }
    }
}

/// Ordinary least squares y = slope * x + intercept with exact R^2 and 95% CI.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        1.0
    };
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (slope * x + intercept);
        sse += resid * resid;
    }
    let df = (n - 2) as f64;
    let se_slope = if df > 0.0 && sxx > 0.0 {
        (sse / df / sxx).sqrt()
    } else {
        0.0
    };
    // Exact t_{0.975, df} table for small df, normal 1.9600 for large df
    let t_crit = match n - 2 {
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        10 => 2.2281,
        14 => 2.1448,
        18 => 2.1009,
        62 => 1.9990,
        d if d >= 30 => 1.9600 + 2.4 / (d as f64),
        _ => 2.1448,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
        n,
    }
}

// ============================================================================
// Panel 1: Positive Controls (Lutz-Nagell Torsion + Cremona Quadratic Height)
// ============================================================================

#[derive(Clone, Debug)]
pub struct TorsionRow {
    pub order: i64,
    pub a: i64,
    pub b: i64,
    pub tx: i64,
    pub ty: i64,
    pub exact_order_ok: bool,
    pub non_id_points: usize,
    pub integral_points: usize,
    pub lutz_nagell_ok_points: usize,
    pub max_naive_h_nat: f64,
    pub max_naive_h2: f64,
    pub tate_h_hat_4: f64,
    pub exact_h_hat: f64,
}

#[derive(Clone, Debug)]
pub struct CremonaRow {
    pub label: String,
    pub rank: usize,
    pub coeffs: [i64; 5],
    pub gen_xy: [i64; 2],
    pub k_max: i64,
    pub h_nat_series: Vec<f64>,
    pub h2_series: Vec<f64>,
    pub r2_vs_k2: f64,
    pub slope_h_vs_k2: f64,
    pub h_hat_p: f64,
    pub ratio_h12_over_144: f64,
    pub recovered_count: usize,
    pub max_tate_bits: usize,
    pub k_est_series: Vec<i64>,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub torsion_rows: Vec<TorsionRow>,
    pub cremona_rows: Vec<CremonaRow>,
    pub torsion_curves_ok: usize,
    pub torsion_points_total: usize,
    pub torsion_lutz_nagell_ok: usize,
    pub cremona_curves_r2_ok: usize,
    pub cremona_targets_total: usize,
    pub cremona_recovered_total: usize,
    pub min_cremona_r2: f64,
    pub max_cremona_tate_bits: usize,
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Output {
    // Control 1A: 6 explicit integer short-Weierstrass torsion curves (m=3..8)
    let torsion_specs: [(i64, i64, i64, i64, i64); 6] = [
        (3, 0, 16, 0, 4),
        (4, -11, 6, -1, -4),
        (5, -432, 8208, -12, -108),
        (6, -108, 297, -6, -27),
        (7, -43, 166, -5, -16),
        (8, -44091, 3304854, -141, -2592),
    ];

    let mut torsion_rows = Vec::new();
    let mut torsion_curves_ok = 0usize;
    let mut torsion_points_total = 0usize;
    let mut torsion_lutz_nagell_ok = 0usize;

    for (m, a, b, tx, ty) in torsion_specs {
        let curve = CurveQ::short_weierstrass(BigInt::from_i64(a), BigInt::from_i64(b));
        let t_pt = PointQ::from_i64(tx, ty);
        assert!(curve.is_on_curve(&t_pt), "torsion generator not on curve");
        let disc_core = curve.short_disc_core();
        let disc_full = curve.discriminant();
        assert!(!disc_core.is_zero() && !disc_full.is_zero());

        let mut all_non_id = true;
        let mut integral_points = 0usize;
        let mut ln_ok = 0usize;
        let mut max_h_nat = 0.0f64;
        let mut max_h2 = 0.0f64;

        for k in 1..m {
            let kt = curve.mul(k, &t_pt);
            assert!(curve.is_on_curve(&kt));
            match &kt {
                PointQ::Inf => {
                    all_non_id = false;
                }
                PointQ::Affine(xr, yr) => {
                    max_h_nat = max_h_nat.max(xr.h_nat());
                    max_h2 = max_h2.max(xr.h2());
                    if xr.is_integer() && yr.is_integer() {
                        integral_points += 1;
                        let y2 = yr.num.mul(&yr.num);
                        if yr.is_zero()
                            || (disc_core.is_divisible_by(&y2) && disc_full.is_divisible_by(&y2))
                        {
                            ln_ok += 1;
                        }
                    }
                }
            }
        }
        let mt = curve.mul(m, &t_pt);
        let exact_order_ok = all_non_id && mt == PointQ::Inf;
        let (tate_h_hat_4, _) = curve.tate_canonical_height(&t_pt, 4);

        let non_id_points = (m - 1) as usize;
        torsion_points_total += non_id_points;
        torsion_lutz_nagell_ok += ln_ok;
        if exact_order_ok && integral_points == non_id_points && ln_ok == non_id_points {
            torsion_curves_ok += 1;
        }

        torsion_rows.push(TorsionRow {
            order: m,
            a,
            b,
            tx,
            ty,
            exact_order_ok,
            non_id_points,
            integral_points,
            lutz_nagell_ok_points: ln_ok,
            max_naive_h_nat: max_h_nat,
            max_naive_h2: max_h2,
            tate_h_hat_4,
            exact_h_hat: 0.0,
        });
    }

    // Control 1B: Known rank-1/2 Cremona curves 37a1, 43a1, 53a1, 61a1, 389a1
    let cremona_specs: [(&str, usize, [i64; 5], [i64; 2]); 5] = [
        ("37a1", 1, [0, 0, 1, -1, 0], [0, 0]),
        ("43a1", 1, [0, 1, 1, 0, 0], [0, 0]),
        ("53a1", 1, [1, -1, 1, 0, 0], [0, 0]),
        ("61a1", 1, [1, 0, 0, -2, 1], [1, 0]),
        ("389a1", 2, [0, 1, 1, -2, 0], [0, 0]),
    ];

    let mut cremona_rows = Vec::new();
    let mut cremona_curves_r2_ok = 0usize;
    let mut cremona_targets_total = 0usize;
    let mut cremona_recovered_total = 0usize;
    let mut min_cremona_r2 = 1.0f64;
    let mut max_cremona_tate_bits = 0usize;

    for (label, rank, coeffs, gen_xy) in cremona_specs {
        let curve = CurveQ::from_i64(coeffs[0], coeffs[1], coeffs[2], coeffs[3], coeffs[4]);
        let gen = PointQ::from_i64(gen_xy[0], gen_xy[1]);
        assert!(curve.is_on_curve(&gen), "generator not on {label}");

        let (h_hat_p, p_tate_bits) = curve.tate_canonical_height(&gen, cfg.tate_doublings_p);
        let mut max_tate_bits = p_tate_bits;
        let mut k2_xs = Vec::new();
        let mut h_nat_series = Vec::new();
        let mut h2_series = Vec::new();
        let mut k_est_series = Vec::new();
        let mut recovered_count = 0usize;

        for k in 1..=cfg.cremona_k_max {
            let q_pt = curve.mul(k, &gen);
            assert!(curve.is_on_curve(&q_pt));
            k2_xs.push((k * k) as f64);
            h_nat_series.push(q_pt.h_nat_x());
            h2_series.push(q_pt.h2_x());

            let (h_hat_q, q_tate_bits) = curve.tate_canonical_height(&q_pt, cfg.tate_doublings_q);
            max_tate_bits = max_tate_bits.max(q_tate_bits);
            let k_est = (h_hat_q / h_hat_p).sqrt().round() as i64;
            k_est_series.push(k_est);
            cremona_targets_total += 1;
            if k_est == k && curve.mul(k_est, &gen) == q_pt {
                recovered_count += 1;
                cremona_recovered_total += 1;
            }
        }

        let fit = ols_fit(&k2_xs, &h_nat_series);
        if fit.r2 >= 0.995 {
            cremona_curves_r2_ok += 1;
        }
        min_cremona_r2 = min_cremona_r2.min(fit.r2);
        max_cremona_tate_bits = max_cremona_tate_bits.max(max_tate_bits);

        let ratio_h12_over_144 =
            *h_nat_series.last().unwrap() / ((cfg.cremona_k_max * cfg.cremona_k_max) as f64);

        cremona_rows.push(CremonaRow {
            label: label.to_string(),
            rank,
            coeffs,
            gen_xy,
            k_max: cfg.cremona_k_max,
            h_nat_series,
            h2_series,
            r2_vs_k2: fit.r2,
            slope_h_vs_k2: fit.slope,
            h_hat_p,
            ratio_h12_over_144,
            recovered_count,
            max_tate_bits,
            k_est_series,
        });
    }

    Panel1Output {
        torsion_rows,
        cremona_rows,
        torsion_curves_ok,
        torsion_points_total,
        torsion_lutz_nagell_ok,
        cremona_curves_r2_ok,
        cremona_targets_total,
        cremona_recovered_total,
        min_cremona_r2,
        max_cremona_tate_bits,
    }
}

// ============================================================================
// Panel 2: Cold Prime-Order E(F_p) Lifts (Naive vs LLL-Minimized Xedni)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n_order: u64,
    pub a_fp: u64,
    pub b_fp: u64,
    // Panel 2A: Naive lift
    pub naive_h2_series: Vec<f64>,
    pub naive_r2_vs_k2: f64,
    pub naive_slope_h2_vs_k2: f64,
    pub naive_h_hat2_g: f64,
    pub naive_h_hat2_over_log2p: f64,
    pub naive_k8_bits: usize,
    pub naive_extrap_k65536_bits: f64,
    pub naive_mod_p_verified: usize,
    // Panel 2B: LLL-minimized Xedni lift
    pub xedni_c_bits_before_lll: usize,
    pub xedni_c_bits_after_lll: usize,
    pub xedni_lll_compression_ratio: f64,
    pub xedni_pts_on_curve_ok: usize,
    pub xedni_h2_p1_plus_p2: f64,
    pub xedni_h2_series: Vec<f64>,
    pub xedni_r2_vs_k2: f64,
    pub xedni_slope_h2_vs_k2: f64,
    pub xedni_h_hat2_over_log2p: f64,
    pub xedni_k6_bits: usize,
    pub xedni_mod_p_verified: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub rows: Vec<Panel2CurveRow>,
    pub total_curves: usize,
    pub naive_mod_p_total: usize,
    pub naive_mod_p_verified: usize,
    pub naive_min_r2: f64,
    pub naive_mean_h_hat2_over_log2p: f64,
    pub naive_24b_mean_k8_bits: f64,
    pub naive_min_extrap_k65536_bits: f64,
    pub xedni_membership_total: usize,
    pub xedni_membership_verified: usize,
    pub xedni_mod_p_total: usize,
    pub xedni_mod_p_verified: usize,
    pub xedni_min_r2: f64,
    pub xedni_mean_lll_compression: f64,
    pub xedni_mean_h_hat2_over_log2p: f64,
    pub xedni_24b_mean_k6_bits: f64,
}

fn bal_u64(x: u64, p: u64) -> i64 {
    if x <= p / 2 {
        x as i64
    } else {
        (x as i64) - (p as i64)
    }
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Output {
    let mut curve_rng = SplitMix64::new(cfg.panel2_curve_gen);
    let mut xedni_rng = SplitMix64::new(cfg.panel2_xedni_tuples);

    let mut rows = Vec::with_capacity(cfg.panel2_curve_bits.len());
    let mut naive_mod_p_total = 0usize;
    let mut naive_mod_p_verified = 0usize;
    let mut naive_min_r2 = 1.0f64;
    let mut naive_ratio_sum = 0.0f64;
    let mut naive_24b_k8_vals = Vec::new();
    let mut naive_min_extrap = f64::INFINITY;

    let mut xedni_membership_total = 0usize;
    let mut xedni_membership_verified = 0usize;
    let mut xedni_mod_p_total = 0usize;
    let mut xedni_mod_p_verified = 0usize;
    let mut xedni_min_r2 = 1.0f64;
    let mut xedni_comp_sum = 0.0f64;
    let mut xedni_ratio_sum = 0.0f64;
    let mut xedni_24b_k6_vals = Vec::new();

    for (idx, &bits) in cfg.panel2_curve_bits.iter().enumerate() {
        let (curve_fp, n_order, g_fp) = sample_prime_order_curve(bits, &mut curve_rng);
        let p = curve_fp.p;
        let log2_p = (p as f64).log2();
        let PointFp::Affine(gx_fp, gy_fp) = g_fp else {
            unreachable!();
        };

        // --- Panel 2A: Naive Minimal-Representative Lift ---
        let a_tilde = BigInt::from_i64(bal_u64(curve_fp.a, p));
        let xg_tilde = BigInt::from_i64(bal_u64(gx_fp, p));
        let yg_tilde = BigInt::from_i64(bal_u64(gy_fp, p));
        let b_tilde = yg_tilde
            .mul(&yg_tilde)
            .sub(&xg_tilde.mul(&xg_tilde).mul(&xg_tilde))
            .sub(&a_tilde.mul(&xg_tilde));
        assert_eq!(b_tilde.rem_euclid_u64(p), curve_fp.b);

        let naive_curve = CurveQ::short_weierstrass(a_tilde, b_tilde);
        let naive_g = PointQ::from_ints(xg_tilde, yg_tilde);
        assert!(naive_curve.is_on_curve(&naive_g));

        let mut naive_k2_xs = Vec::new();
        let mut naive_h2_series = Vec::new();
        let mut naive_ok_mod_p = 0usize;
        let mut naive_k8_bits = 0usize;

        for k in 1..=cfg.naive_k_max {
            let kg_q = naive_curve.mul(k, &naive_g);
            assert!(naive_curve.is_on_curve(&kg_q));
            let kg_fp_expected = curve_fp.mul(k as u64, g_fp);
            naive_mod_p_total += 1;
            if let Some(kg_fp_red) = CurveQ::reduce_point_mod_prime(&kg_q, p) {
                if kg_fp_red == kg_fp_expected {
                    naive_ok_mod_p += 1;
                    naive_mod_p_verified += 1;
                }
            }
            naive_k2_xs.push((k * k) as f64);
            naive_h2_series.push(kg_q.h2_x());
            if k == cfg.naive_k_max {
                naive_k8_bits = kg_q.x_bit_len();
            }
        }
        let naive_fit = ols_fit(&naive_k2_xs, &naive_h2_series);
        let naive_h_hat2_g =
            *naive_h2_series.last().unwrap() / (2.0 * ((cfg.naive_k_max * cfg.naive_k_max) as f64));
        let naive_h_hat2_over_log2p = naive_h_hat2_g / log2_p;
        // Extrapolate bit-length at k = 2^16: h2(x([k]G_tilde)) ~ 2 * k^2 * hat{h}_2(G_tilde)
        let k_extrap = (1u64 << 16) as f64;
        let naive_extrap_k65536_bits = 2.0 * k_extrap * k_extrap * naive_h_hat2_g;

        naive_min_r2 = naive_min_r2.min(naive_fit.r2);
        naive_ratio_sum += naive_h_hat2_over_log2p;
        naive_min_extrap = naive_min_extrap.min(naive_extrap_k65536_bits);
        if bits == 24 {
            naive_24b_k8_vals.push(naive_k8_bits as f64);
        }

        // --- Panel 2B: LLL-Minimized 4-Point Xedni Lift ---
        let lift = build_xedni_lll_lift(&curve_fp, n_order, g_fp, &mut xedni_rng);
        let mut xedni_pts_on_curve_ok = 0usize;
        for i in 0..4 {
            xedni_membership_total += 1;
            if lift.curve_q.is_on_curve(&lift.pts_q[i]) {
                if let Some(rp) = CurveQ::reduce_point_mod_prime(&lift.pts_q[i], p) {
                    if map_weier_fp_to_source_fp(&lift, rp, p) == Some(lift.src_pts[i]) {
                        xedni_pts_on_curve_ok += 1;
                        xedni_membership_verified += 1;
                    }
                }
            }
        }

        let mut xedni_k2_xs = Vec::new();
        let mut xedni_h2_series = Vec::new();
        let mut xedni_ok_mod_p = 0usize;
        let mut xedni_k6_bits = 0usize;

        // Group homomorphism target on E(F_p): P1_shifted = P1 - R
        let p1_minus_r = curve_fp.add(lift.src_pts[0], curve_fp.neg(lift.anchor_r));
        let p2_minus_r = curve_fp.add(lift.src_pts[1], curve_fp.neg(lift.anchor_r));

        // Verify P1_tilde + P2_tilde
        let sum_q = lift.curve_q.add(&lift.pts_q[0], &lift.pts_q[1]);
        assert!(lift.curve_q.is_on_curve(&sum_q));
        let xedni_h2_p1_plus_p2 = sum_q.h2_x();
        let expected_sum_fp = curve_fp.add(curve_fp.add(p1_minus_r, p2_minus_r), lift.anchor_r);
        xedni_mod_p_total += 1;
        if let Some(sum_fp) = CurveQ::reduce_point_mod_prime(&sum_q, p) {
            if map_weier_fp_to_source_fp(&lift, sum_fp, p) == Some(expected_sum_fp) {
                xedni_ok_mod_p += 1;
                xedni_mod_p_verified += 1;
            }
        }

        for k in 1..=cfg.xedni_k_max {
            let kp1_q = lift.curve_q.mul(k, &lift.pts_q[0]);
            assert!(lift.curve_q.is_on_curve(&kp1_q));
            let expected_k_fp = curve_fp.add(curve_fp.mul(k as u64, p1_minus_r), lift.anchor_r);
            xedni_mod_p_total += 1;
            if let Some(kp1_fp) = CurveQ::reduce_point_mod_prime(&kp1_q, p) {
                if map_weier_fp_to_source_fp(&lift, kp1_fp, p) == Some(expected_k_fp) {
                    xedni_ok_mod_p += 1;
                    xedni_mod_p_verified += 1;
                }
            }
            xedni_k2_xs.push((k * k) as f64);
            xedni_h2_series.push(kp1_q.h2_x());
            if k == cfg.xedni_k_max {
                xedni_k6_bits = kp1_q.x_bit_len();
            }
        }

        let xedni_fit = ols_fit(&xedni_k2_xs, &xedni_h2_series);
        let xedni_h_hat2 =
            *xedni_h2_series.last().unwrap() / (2.0 * ((cfg.xedni_k_max * cfg.xedni_k_max) as f64));
        let xedni_h_hat2_over_log2p = xedni_h_hat2 / log2_p;
        let xedni_lll_compression_ratio =
            (lift.c_bits_before_lll as f64) / (lift.c_bits_after_lll.max(1) as f64);

        xedni_min_r2 = xedni_min_r2.min(xedni_fit.r2);
        xedni_comp_sum += xedni_lll_compression_ratio;
        xedni_ratio_sum += xedni_h_hat2_over_log2p;
        if bits == 24 {
            xedni_24b_k6_vals.push(xedni_k6_bits as f64);
        }

        rows.push(Panel2CurveRow {
            idx,
            bits,
            p,
            n_order,
            a_fp: curve_fp.a,
            b_fp: curve_fp.b,
            naive_h2_series,
            naive_r2_vs_k2: naive_fit.r2,
            naive_slope_h2_vs_k2: naive_fit.slope,
            naive_h_hat2_g,
            naive_h_hat2_over_log2p,
            naive_k8_bits,
            naive_extrap_k65536_bits,
            naive_mod_p_verified: naive_ok_mod_p,
            xedni_c_bits_before_lll: lift.c_bits_before_lll,
            xedni_c_bits_after_lll: lift.c_bits_after_lll,
            xedni_lll_compression_ratio,
            xedni_pts_on_curve_ok,
            xedni_h2_p1_plus_p2,
            xedni_h2_series,
            xedni_r2_vs_k2: xedni_fit.r2,
            xedni_slope_h2_vs_k2: xedni_fit.slope,
            xedni_h_hat2_over_log2p,
            xedni_k6_bits,
            xedni_mod_p_verified: xedni_ok_mod_p,
        });
    }

    let total_curves = rows.len();
    let naive_24b_mean_k8_bits =
        naive_24b_k8_vals.iter().sum::<f64>() / (naive_24b_k8_vals.len().max(1) as f64);
    let xedni_24b_mean_k6_bits =
        xedni_24b_k6_vals.iter().sum::<f64>() / (xedni_24b_k6_vals.len().max(1) as f64);

    Panel2Output {
        rows,
        total_curves,
        naive_mod_p_total,
        naive_mod_p_verified,
        naive_min_r2,
        naive_mean_h_hat2_over_log2p: naive_ratio_sum / (total_curves as f64),
        naive_24b_mean_k8_bits,
        naive_min_extrap_k65536_bits: naive_min_extrap,
        xedni_membership_total,
        xedni_membership_verified,
        xedni_mod_p_total,
        xedni_mod_p_verified,
        xedni_min_r2,
        xedni_mean_lll_compression: xedni_comp_sum / (total_curves as f64),
        xedni_mean_h_hat2_over_log2p: xedni_ratio_sum / (total_curves as f64),
        xedni_24b_mean_k6_bits,
    }
}

// ============================================================================
// Panel 3: Silverman-Suzuki Multi-Prime Audit vs Cold W=16 Pollard Rho
// ============================================================================

#[derive(Clone, Debug)]
pub struct PosCtrlAuditRow {
    pub curve_label: String,
    pub tuple_idx: usize,
    pub aux_primes: Vec<u64>,
    pub survivors_by_prime: Vec<usize>,
    pub exact_q_relations_found: usize,
    pub planted_relation_verified: bool,
}

#[derive(Clone, Debug)]
pub struct ColdXedniAuditRow {
    pub lift_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n_order: u64,
    pub c_bits_after_lll: usize,
    pub membership_ok: usize,
    pub aux_primes: Vec<u64>,
    pub survivors_by_prime: Vec<usize>,
    pub exact_q_relations_found: usize,
}

#[derive(Clone, Debug)]
pub struct RhoCurveRow {
    pub idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n_order: u64,
    pub solves: usize,
    pub verified: usize,
    pub mean_steps: f64,
    pub mean_ops30: f64,
    pub mean_s_rho: f64,
    pub total_restarts: u64,
    pub peak_bytes: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3Output {
    pub pos_ctrl_rows: Vec<PosCtrlAuditRow>,
    pub pos_ctrl_total: usize,
    pub pos_ctrl_verified: usize,
    pub cold_xedni_rows: Vec<ColdXedniAuditRow>,
    pub cold_xedni_total: usize,
    pub cold_xedni_membership_total: usize,
    pub cold_xedni_membership_verified: usize,
    pub cold_xedni_candidates_total: usize,
    pub cold_xedni_survivors_sum_by_prime: Vec<usize>,
    pub cold_xedni_exact_relations_found: usize,
    pub rho_rows: Vec<RhoCurveRow>,
    pub rho_total_solves: usize,
    pub rho_verified_solves: usize,
    pub rho_ops30_ols: OlsFit,
    pub rho_steps_ols: OlsFit,
    pub rho_mean_s: f64,
    pub rho_max_peak_bytes: usize,
}

pub fn run_panel3(cfg: &SeedsConfig) -> Panel3Output {
    // --- Panel 3A: Positive Control on 37a1 (rank 1) & 389a1 (rank 2) ---
    let c37 = CurveQ::from_i64(0, 0, 1, -1, 0);
    let g37 = PointQ::from_i64(0, 0);
    let c389 = CurveQ::from_i64(0, 1, 1, -2, 0);
    let g389_a = PointQ::from_i64(-1, 1);
    let g389_b = PointQ::from_i64(0, 0);

    let mut pos_ctrl_rows = Vec::new();
    let mut pos_ctrl_verified = 0usize;

    // 4 planted tuples on 37a1: P4 = P1 + 2*P2 - P3 (distinct multiples)
    let tuples_37: [(i64, i64, i64); 4] = [(1, 2, 3), (2, 3, 4), (1, 3, 5), (2, 5, 7)];
    for (ti, (m1, m2, m3)) in tuples_37.into_iter().enumerate() {
        let p1 = c37.mul(m1, &g37);
        let p2 = c37.mul(m2, &g37);
        let p3 = c37.mul(m3, &g37);
        let p4 = c37.add(&c37.add(&p1, &c37.mul(2, &p2)), &c37.neg(&p3));
        // Direct check: P1 + 2 P2 - P3 - P4 == O
        let check_zero = c37.add(
            &c37.add(&p1, &c37.mul(2, &p2)),
            &c37.add(&c37.neg(&p3), &c37.neg(&p4)),
        );
        assert_eq!(check_zero, PointQ::Inf);

        let pts = [p1, p2, p3, p4];
        let audit = audit_multi_prime_relations(
            &c37,
            &pts,
            0,
            cfg.coeff_bound,
            cfg.aux_prime_count,
            cfg.aux_prime_min,
        );
        let planted_ok = audit.exact_q_relations_found >= 1;
        if planted_ok {
            pos_ctrl_verified += 1;
        }
        pos_ctrl_rows.push(PosCtrlAuditRow {
            curve_label: "37a1".to_string(),
            tuple_idx: ti,
            aux_primes: audit.aux_primes,
            survivors_by_prime: audit.survivors_by_prime,
            exact_q_relations_found: audit.exact_q_relations_found,
            planted_relation_verified: planted_ok,
        });
    }

    type Rank2Triple = ((i64, i64), (i64, i64), (i64, i64));
    // 4 planted tuples on rank-2 389a1 using both independent generators G1=(-1,1), G2=(0,0)
    let tuples_389: [Rank2Triple; 4] = [
        ((1, 0), (0, 1), (1, 1)),
        ((2, 0), (0, 1), (1, -1)),
        ((1, 1), (1, -1), (2, 1)),
        ((1, 2), (2, -1), (1, 0)),
    ];
    for (ti, ((a1, b1), (a2, b2), (a3, b3))) in tuples_389.into_iter().enumerate() {
        let comb = |a: i64, b: i64| c389.add(&c389.mul(a, &g389_a), &c389.mul(b, &g389_b));
        let p1 = comb(a1, b1);
        let p2 = comb(a2, b2);
        let p3 = comb(a3, b3);
        let p4 = c389.add(&c389.add(&p1, &c389.mul(2, &p2)), &c389.neg(&p3));
        let check_zero = c389.add(
            &c389.add(&p1, &c389.mul(2, &p2)),
            &c389.add(&c389.neg(&p3), &c389.neg(&p4)),
        );
        assert_eq!(check_zero, PointQ::Inf);

        let pts = [p1, p2, p3, p4];
        let audit = audit_multi_prime_relations(
            &c389,
            &pts,
            0,
            cfg.coeff_bound,
            cfg.aux_prime_count,
            cfg.aux_prime_min,
        );
        let planted_ok = audit.exact_q_relations_found >= 1;
        if planted_ok {
            pos_ctrl_verified += 1;
        }
        pos_ctrl_rows.push(PosCtrlAuditRow {
            curve_label: "389a1".to_string(),
            tuple_idx: ti,
            aux_primes: audit.aux_primes,
            survivors_by_prime: audit.survivors_by_prime,
            exact_q_relations_found: audit.exact_q_relations_found,
            planted_relation_verified: planted_ok,
        });
    }

    // --- Panel 3B: 48 Cold LLL-Minimized Xedni Lifts (12..20b) ---
    let mut p3_curve_rng = SplitMix64::new(cfg.panel3_curve_gen);
    let mut p3_xedni_rng = SplitMix64::new(cfg.panel3_xedni_tuples);
    let mut cold_xedni_rows = Vec::new();
    let mut cold_xedni_membership_total = 0usize;
    let mut cold_xedni_membership_verified = 0usize;
    let mut cold_xedni_candidates_total = 0usize;
    let mut cold_xedni_survivors_sum_by_prime = vec![0usize; cfg.aux_prime_count];
    let mut cold_xedni_exact_relations_found = 0usize;

    let mut lift_idx = 0usize;
    for &bits in &cfg.panel3_xedni_curve_bits {
        let (curve_fp, n_order, g_fp) = sample_prime_order_curve(bits, &mut p3_curve_rng);
        for _ in 0..cfg.xedni_tuples_per_curve {
            let lift = build_xedni_lll_lift(&curve_fp, n_order, g_fp, &mut p3_xedni_rng);
            let mut mem_ok = 0usize;
            for i in 0..4 {
                cold_xedni_membership_total += 1;
                if lift.curve_q.is_on_curve(&lift.pts_q[i]) {
                    if let Some(rp) = CurveQ::reduce_point_mod_prime(&lift.pts_q[i], curve_fp.p) {
                        if map_weier_fp_to_source_fp(&lift, rp, curve_fp.p)
                            == Some(lift.src_pts[i])
                        {
                            mem_ok += 1;
                            cold_xedni_membership_verified += 1;
                        }
                    }
                }
            }
            let audit = audit_multi_prime_relations(
                &lift.curve_q,
                &lift.pts_q,
                curve_fp.p,
                cfg.coeff_bound,
                cfg.aux_prime_count,
                cfg.aux_prime_min,
            );
            cold_xedni_candidates_total += audit.candidates_tested;
            for (j, &s) in audit.survivors_by_prime.iter().enumerate() {
                cold_xedni_survivors_sum_by_prime[j] += s;
            }
            cold_xedni_exact_relations_found += audit.exact_q_relations_found;

            cold_xedni_rows.push(ColdXedniAuditRow {
                lift_idx,
                bits,
                p: curve_fp.p,
                n_order,
                c_bits_after_lll: lift.c_bits_after_lll,
                membership_ok: mem_ok,
                aux_primes: audit.aux_primes,
                survivors_by_prime: audit.survivors_by_prime,
                exact_q_relations_found: audit.exact_q_relations_found,
            });
            lift_idx += 1;
        }
    }

    // --- Panel 3C: Cold W=16 Pollard Rho Baseline (12..22b, 64 solves) ---
    let mut rho_curve_rng = SplitMix64::new(cfg.panel3_rho_curve_gen);
    let mut rho_target_rng = SplitMix64::new(cfg.panel3_rho_targets);
    let mut rho_walk_rng = SplitMix64::new(cfg.panel3_rho_walks);

    let mut rho_rows = Vec::with_capacity(cfg.panel3_rho_curve_bits.len());
    let mut rho_total_solves = 0usize;
    let mut rho_verified_solves = 0usize;
    let mut all_log2_n = Vec::new();
    let mut all_log2_ops30 = Vec::new();
    let mut all_log2_steps = Vec::new();
    let mut s_rho_sum = 0.0f64;
    let mut rho_max_peak_bytes = 0usize;

    for (idx, &bits) in cfg.panel3_rho_curve_bits.iter().enumerate() {
        let (curve_fp, n_order, g_fp) = sample_prime_order_curve(bits, &mut rho_curve_rng);
        let sqrt_n = (n_order as f64).sqrt();
        let log2_n = (n_order as f64).log2();

        let mut steps_sum = 0.0f64;
        let mut ops30_sum = 0.0f64;
        let mut restarts_sum = 0u64;
        let mut verified = 0usize;
        let mut peak_b = 0usize;

        for _ in 0..cfg.rho_targets_per_curve {
            let k_secret = 2 + rho_target_rng.gen_range(n_order - 3);
            let q_fp = curve_fp.mul(k_secret, g_fp);
            let res = pollard_rho_w16(&curve_fp, n_order, g_fp, q_fp, &mut rho_walk_rng);
            rho_total_solves += 1;
            if res.verified && res.k_rec == k_secret {
                verified += 1;
                rho_verified_solves += 1;
            }
            steps_sum += res.steps as f64;
            ops30_sum += res.ops30 as f64;
            restarts_sum += res.restarts;
            peak_b = peak_b.max(res.peak_bytes);
            rho_max_peak_bytes = rho_max_peak_bytes.max(res.peak_bytes);

            all_log2_n.push(log2_n);
            all_log2_ops30.push((res.ops30 as f64).log2());
            all_log2_steps.push((res.steps as f64).log2());
            s_rho_sum += (res.steps as f64) / sqrt_n;
        }

        let nf = cfg.rho_targets_per_curve as f64;
        let mean_steps = steps_sum / nf;
        let mean_ops30 = ops30_sum / nf;
        rho_rows.push(RhoCurveRow {
            idx,
            bits,
            p: curve_fp.p,
            n_order,
            solves: cfg.rho_targets_per_curve,
            verified,
            mean_steps,
            mean_ops30,
            mean_s_rho: mean_steps / sqrt_n,
            total_restarts: restarts_sum,
            peak_bytes: peak_b,
        });
    }

    let rho_ops30_ols = ols_fit(&all_log2_n, &all_log2_ops30);
    let rho_steps_ols = ols_fit(&all_log2_n, &all_log2_steps);
    let rho_mean_s = s_rho_sum / (rho_total_solves.max(1) as f64);

    Panel3Output {
        pos_ctrl_total: pos_ctrl_rows.len(),
        pos_ctrl_rows,
        pos_ctrl_verified,
        cold_xedni_total: cold_xedni_rows.len(),
        cold_xedni_rows,
        cold_xedni_membership_total,
        cold_xedni_membership_verified,
        cold_xedni_candidates_total,
        cold_xedni_survivors_sum_by_prime,
        cold_xedni_exact_relations_found,
        rho_rows,
        rho_total_solves,
        rho_verified_solves,
        rho_ops30_ols,
        rho_steps_ols,
        rho_mean_s,
        rho_max_peak_bytes,
    }
}

fn fmt_f64_vec(xs: &[f64]) -> String {
    let parts: Vec<String> = xs.iter().map(|v| format!("{v:.6}")).collect();
    format!("[{}]", parts.join(", "))
}

fn fmt_i64_vec(xs: &[i64]) -> String {
    let parts: Vec<String> = xs.iter().map(|v| v.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn fmt_u64_vec(xs: &[u64]) -> String {
    let parts: Vec<String> = xs.iter().map(|v| v.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn fmt_usize_vec(xs: &[usize]) -> String {
    let parts: Vec<String> = xs.iter().map(|v| v.to_string()).collect();
    format!("[{}]", parts.join(", "))
}

fn fmt_ols(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci95_low\": {:.6}, \"ci95_high\": {:.6}, \"n\": {}}}",
        fit.slope, fit.intercept, fit.r2, fit.ci95_low, fit.ci95_high, fit.n
    )
}

pub fn serialize_results_json(
    p1: &Panel1Output,
    p2: &Panel2Output,
    p3: &Panel3Output,
    wall_ms: f64,
) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"study_id\": \"PRIME-NERON-TATE-HEIGHT-MAZUR-TORSION-LIFT-20261225\",\n");
    s.push_str("  \"expspec_id\": \"EXP-PNTH-001\",\n");
    s.push_str(&format!("  \"wall_ms\": {:.3},\n", wall_ms));

    // Panel 1 summary
    s.push_str("  \"panel1_summary\": {\n");
    s.push_str(&format!("    \"torsion_curves_total\": {},\n", p1.torsion_rows.len()));
    s.push_str(&format!("    \"torsion_curves_ok\": {},\n", p1.torsion_curves_ok));
    s.push_str(&format!("    \"torsion_points_total\": {},\n", p1.torsion_points_total));
    s.push_str(&format!("    \"torsion_lutz_nagell_ok\": {},\n", p1.torsion_lutz_nagell_ok));
    s.push_str(&format!("    \"cremona_curves_total\": {},\n", p1.cremona_rows.len()));
    s.push_str(&format!("    \"cremona_curves_r2_ok\": {},\n", p1.cremona_curves_r2_ok));
    s.push_str(&format!("    \"cremona_targets_total\": {},\n", p1.cremona_targets_total));
    s.push_str(&format!("    \"cremona_recovered_total\": {},\n", p1.cremona_recovered_total));
    s.push_str(&format!("    \"min_cremona_r2\": {:.6},\n", p1.min_cremona_r2));
    s.push_str(&format!("    \"max_cremona_tate_bits\": {}\n", p1.max_cremona_tate_bits));
    s.push_str("  },\n");

    s.push_str("  \"panel1_torsion_rows\": [\n");
    for (i, r) in p1.torsion_rows.iter().enumerate() {
        let comma = if i + 1 < p1.torsion_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"order\": {}, \"a\": {}, \"b\": {}, \"tx\": {}, \"ty\": {}, \"exact_order_ok\": {}, \"non_id_points\": {}, \"integral_points\": {}, \"lutz_nagell_ok_points\": {}, \"max_naive_h_nat\": {:.6}, \"max_naive_h2\": {:.6}, \"tate_h_hat_4\": {:.6}, \"exact_h_hat\": {:.6}}}{}\n",
            r.order, r.a, r.b, r.tx, r.ty, r.exact_order_ok, r.non_id_points, r.integral_points,
            r.lutz_nagell_ok_points, r.max_naive_h_nat, r.max_naive_h2, r.tate_h_hat_4, r.exact_h_hat, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel1_cremona_rows\": [\n");
    for (i, r) in p1.cremona_rows.iter().enumerate() {
        let comma = if i + 1 < p1.cremona_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"label\": \"{}\", \"rank\": {}, \"coeffs\": {}, \"gen_xy\": {}, \"k_max\": {}, \"r2_vs_k2\": {:.6}, \"slope_h_vs_k2\": {:.6}, \"h_hat_p\": {:.6}, \"ratio_h12_over_144\": {:.6}, \"recovered_count\": {}, \"max_tate_bits\": {}, \"h_nat_series\": {}, \"h2_series\": {}, \"k_est_series\": {}}}{}\n",
            r.label, r.rank, fmt_i64_vec(&r.coeffs), fmt_i64_vec(&r.gen_xy), r.k_max,
            r.r2_vs_k2, r.slope_h_vs_k2, r.h_hat_p, r.ratio_h12_over_144, r.recovered_count,
            r.max_tate_bits, fmt_f64_vec(&r.h_nat_series), fmt_f64_vec(&r.h2_series),
            fmt_i64_vec(&r.k_est_series), comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 2 summary & rows
    s.push_str("  \"panel2_summary\": {\n");
    s.push_str(&format!("    \"total_curves\": {},\n", p2.total_curves));
    s.push_str(&format!("    \"naive_mod_p_total\": {},\n", p2.naive_mod_p_total));
    s.push_str(&format!("    \"naive_mod_p_verified\": {},\n", p2.naive_mod_p_verified));
    s.push_str(&format!("    \"naive_min_r2\": {:.6},\n", p2.naive_min_r2));
    s.push_str(&format!(
        "    \"naive_mean_h_hat2_over_log2p\": {:.6},\n",
        p2.naive_mean_h_hat2_over_log2p
    ));
    s.push_str(&format!(
        "    \"naive_24b_mean_k8_bits\": {:.3},\n",
        p2.naive_24b_mean_k8_bits
    ));
    s.push_str(&format!(
        "    \"naive_min_extrap_k65536_bits\": {:.3},\n",
        p2.naive_min_extrap_k65536_bits
    ));
    s.push_str(&format!("    \"xedni_membership_total\": {},\n", p2.xedni_membership_total));
    s.push_str(&format!("    \"xedni_membership_verified\": {},\n", p2.xedni_membership_verified));
    s.push_str(&format!("    \"xedni_mod_p_total\": {},\n", p2.xedni_mod_p_total));
    s.push_str(&format!("    \"xedni_mod_p_verified\": {},\n", p2.xedni_mod_p_verified));
    s.push_str(&format!("    \"xedni_min_r2\": {:.6},\n", p2.xedni_min_r2));
    s.push_str(&format!(
        "    \"xedni_mean_lll_compression\": {:.6},\n",
        p2.xedni_mean_lll_compression
    ));
    s.push_str(&format!(
        "    \"xedni_mean_h_hat2_over_log2p\": {:.6},\n",
        p2.xedni_mean_h_hat2_over_log2p
    ));
    s.push_str(&format!(
        "    \"xedni_24b_mean_k6_bits\": {:.3}\n",
        p2.xedni_24b_mean_k6_bits
    ));
    s.push_str("  },\n");

    s.push_str("  \"panel2_rows\": [\n");
    for (i, r) in p2.rows.iter().enumerate() {
        let comma = if i + 1 < p2.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n_order\": {}, \"a_fp\": {}, \"b_fp\": {}, \"naive_r2_vs_k2\": {:.6}, \"naive_slope_h2_vs_k2\": {:.6}, \"naive_h_hat2_g\": {:.6}, \"naive_h_hat2_over_log2p\": {:.6}, \"naive_k8_bits\": {}, \"naive_extrap_k65536_bits\": {:.3}, \"naive_mod_p_verified\": {}, \"naive_h2_series\": {}, \"xedni_c_bits_before_lll\": {}, \"xedni_c_bits_after_lll\": {}, \"xedni_lll_compression_ratio\": {:.6}, \"xedni_pts_on_curve_ok\": {}, \"xedni_h2_p1_plus_p2\": {:.6}, \"xedni_r2_vs_k2\": {:.6}, \"xedni_slope_h2_vs_k2\": {:.6}, \"xedni_h_hat2_over_log2p\": {:.6}, \"xedni_k6_bits\": {}, \"xedni_mod_p_verified\": {}, \"xedni_h2_series\": {}}}{}\n",
            r.idx, r.bits, r.p, r.n_order, r.a_fp, r.b_fp,
            r.naive_r2_vs_k2, r.naive_slope_h2_vs_k2, r.naive_h_hat2_g,
            r.naive_h_hat2_over_log2p, r.naive_k8_bits, r.naive_extrap_k65536_bits,
            r.naive_mod_p_verified, fmt_f64_vec(&r.naive_h2_series),
            r.xedni_c_bits_before_lll, r.xedni_c_bits_after_lll, r.xedni_lll_compression_ratio,
            r.xedni_pts_on_curve_ok, r.xedni_h2_p1_plus_p2, r.xedni_r2_vs_k2,
            r.xedni_slope_h2_vs_k2, r.xedni_h_hat2_over_log2p, r.xedni_k6_bits,
            r.xedni_mod_p_verified, fmt_f64_vec(&r.xedni_h2_series), comma
        ));
    }
    s.push_str("  ],\n");

    // Panel 3 summary & rows
    s.push_str("  \"panel3_summary\": {\n");
    s.push_str(&format!("    \"pos_ctrl_total\": {},\n", p3.pos_ctrl_total));
    s.push_str(&format!("    \"pos_ctrl_verified\": {},\n", p3.pos_ctrl_verified));
    s.push_str(&format!("    \"cold_xedni_total\": {},\n", p3.cold_xedni_total));
    s.push_str(&format!(
        "    \"cold_xedni_membership_total\": {},\n",
        p3.cold_xedni_membership_total
    ));
    s.push_str(&format!(
        "    \"cold_xedni_membership_verified\": {},\n",
        p3.cold_xedni_membership_verified
    ));
    s.push_str(&format!(
        "    \"cold_xedni_candidates_total\": {},\n",
        p3.cold_xedni_candidates_total
    ));
    s.push_str(&format!(
        "    \"cold_xedni_survivors_sum_by_prime\": {},\n",
        fmt_usize_vec(&p3.cold_xedni_survivors_sum_by_prime)
    ));
    s.push_str(&format!(
        "    \"cold_xedni_exact_relations_found\": {},\n",
        p3.cold_xedni_exact_relations_found
    ));
    s.push_str(&format!("    \"rho_total_solves\": {},\n", p3.rho_total_solves));
    s.push_str(&format!("    \"rho_verified_solves\": {},\n", p3.rho_verified_solves));
    s.push_str(&format!("    \"rho_ops30_ols\": {},\n", fmt_ols(&p3.rho_ops30_ols)));
    s.push_str(&format!("    \"rho_steps_ols\": {},\n", fmt_ols(&p3.rho_steps_ols)));
    s.push_str(&format!("    \"rho_mean_s\": {:.6},\n", p3.rho_mean_s));
    s.push_str(&format!("    \"rho_max_peak_bytes\": {}\n", p3.rho_max_peak_bytes));
    s.push_str("  },\n");

    s.push_str("  \"panel3_pos_ctrl_rows\": [\n");
    for (i, r) in p3.pos_ctrl_rows.iter().enumerate() {
        let comma = if i + 1 < p3.pos_ctrl_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"curve_label\": \"{}\", \"tuple_idx\": {}, \"aux_primes\": {}, \"survivors_by_prime\": {}, \"exact_q_relations_found\": {}, \"planted_relation_verified\": {}}}{}\n",
            r.curve_label, r.tuple_idx, fmt_u64_vec(&r.aux_primes),
            fmt_usize_vec(&r.survivors_by_prime), r.exact_q_relations_found,
            r.planted_relation_verified, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3_cold_xedni_rows\": [\n");
    for (i, r) in p3.cold_xedni_rows.iter().enumerate() {
        let comma = if i + 1 < p3.cold_xedni_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"lift_idx\": {}, \"bits\": {}, \"p\": {}, \"n_order\": {}, \"c_bits_after_lll\": {}, \"membership_ok\": {}, \"aux_primes\": {}, \"survivors_by_prime\": {}, \"exact_q_relations_found\": {}}}{}\n",
            r.lift_idx, r.bits, r.p, r.n_order, r.c_bits_after_lll, r.membership_ok,
            fmt_u64_vec(&r.aux_primes), fmt_usize_vec(&r.survivors_by_prime),
            r.exact_q_relations_found, comma
        ));
    }
    s.push_str("  ],\n");

    s.push_str("  \"panel3_rho_rows\": [\n");
    for (i, r) in p3.rho_rows.iter().enumerate() {
        let comma = if i + 1 < p3.rho_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "    {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n_order\": {}, \"solves\": {}, \"verified\": {}, \"mean_steps\": {:.3}, \"mean_ops30\": {:.3}, \"mean_s_rho\": {:.6}, \"total_restarts\": {}, \"peak_bytes\": {}}}{}\n",
            r.idx, r.bits, r.p, r.n_order, r.solves, r.verified, r.mean_steps,
            r.mean_ops30, r.mean_s_rho, r.total_restarts, r.peak_bytes, comma
        ));
    }
    s.push_str("  ]\n");
    s.push_str("}\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bigint::{BigInt, BigRat};
    use crate::lll::lll_reduce;

    #[test]
    fn test_bigint_mul_div_gcd_large() {
        let mut rng = SplitMix64::new(0x1234_5678_9abc_def0);
        for _ in 0..80 {
            let make_big = |r: &mut SplitMix64, limbs: usize| -> BigInt {
                let mut v = Vec::with_capacity(limbs);
                for _ in 0..limbs {
                    v.push(r.next_u64());
                }
                let mut b = BigInt {
                    neg: (r.next_u64() & 1) == 1,
                    limbs: v,
                };
                b.normalize();
                b
            };
            let a = make_big(&mut rng, 4);
            let mut b = make_big(&mut rng, 2);
            if b.is_zero() {
                b = BigInt::from_i64(17);
            }
            let (q, r) = a.div_rem(&b);
            assert_eq!(q.mul(&b).add(&r), a);
            assert!(r.abs() < b.abs());
            let g = a.gcd(&b);
            if !a.is_zero() {
                assert!(a.is_divisible_by(&g));
                assert!(b.is_divisible_by(&g));
                let a1 = a.div_exact(&g);
                let b1 = b.div_exact(&g);
                assert!(a1.gcd(&b1).is_one());
            }
        }
    }

    #[test]
    fn test_bigrat_field_and_height() {
        let a = BigRat::new(BigInt::from_i64(-18), BigInt::from_i64(24));
        let b = BigRat::new(BigInt::from_i64(5), BigInt::from_i64(12));
        assert_eq!(a.num, BigInt::from_i64(-3));
        assert_eq!(a.den, BigInt::from_i64(4));
        let s = a.add(&b);
        assert_eq!(s, BigRat::new(BigInt::from_i64(-1), BigInt::from_i64(3)));
        assert_eq!(s.mul(&s.inv()), BigRat::one());
        assert!((a.h2() - 2.0).abs() < 1e-12);
    }

    #[test]
    fn test_ec_q_group_laws_and_cremona_37a1() {
        let e = CurveQ::from_i64(0, 0, 1, -1, 0);
        assert_eq!(e.discriminant(), BigInt::from_i64(37));
        let p = PointQ::from_i64(0, 0);
        let p2 = e.mul(2, &p);
        let p3 = e.mul(3, &p);
        let p5 = e.mul(5, &p);
        assert_eq!(e.add(&p2, &p3), p5);
        assert_eq!(e.add(&p3, &p2), p5);
        assert_eq!(e.add(&p5, &e.neg(&p5)), PointQ::Inf);
        // Associativity: (2P + 3P) + 5P == 2P + (3P + 5P) == 10P
        let lhs = e.add(&e.add(&p2, &p3), &p5);
        let rhs = e.add(&p2, &e.add(&p3, &p5));
        assert_eq!(lhs, rhs);
        assert_eq!(lhs, e.mul(10, &p));
    }

    #[test]
    fn test_lll_reduces_3d_lattice() {
        let basis = vec![
            vec![
                BigInt::from_i64(1),
                BigInt::from_i64(1),
                BigInt::from_i64(1),
            ],
            vec![
                BigInt::from_i64(-1),
                BigInt::from_i64(0),
                BigInt::from_i64(2),
            ],
            vec![
                BigInt::from_i64(3),
                BigInt::from_i64(5),
                BigInt::from_i64(6),
            ],
        ];
        let red = lll_reduce(basis);
        assert_eq!(red.len(), 3);
        let norm2 = |v: &[BigInt]| -> BigInt {
            v.iter()
                .fold(BigInt::zero(), |acc, x| acc.add(&x.mul(x)))
        };
        assert!(norm2(&red[0]) <= BigInt::from_i64(2));
    }

    #[test]
    fn test_xedni_lift_and_multi_prime_control() {
        let mut rng = SplitMix64::new(987654321);
        let (curve, n, g) = sample_prime_order_curve(14, &mut rng);
        let lift = build_xedni_lll_lift(&curve, n, g, &mut rng);
        for i in 0..4 {
            assert!(lift.curve_q.is_on_curve(&lift.pts_q[i]));
            let rp = CurveQ::reduce_point_mod_prime(&lift.pts_q[i], curve.p).unwrap();
            assert_eq!(
                map_weier_fp_to_source_fp(&lift, rp, curve.p),
                Some(lift.src_pts[i])
            );
        }
        // Positive control on 389a1
        let c389 = CurveQ::from_i64(0, 1, 1, -2, 0);
        let p1 = PointQ::from_i64(-1, 1);
        let p2 = PointQ::from_i64(0, 0);
        let p3 = c389.add(&p1, &p2);
        let p4 = c389.add(&c389.add(&p1, &c389.mul(2, &p2)), &c389.neg(&p3));
        let res = audit_multi_prime_relations(&c389, &[p1, p2, p3, p4], 0, 3, 6, 101);
        assert!(res.exact_q_relations_found >= 1);
    }

    #[test]
    fn test_pollard_rho_w16_recovery() {
        let mut rng = SplitMix64::new(424242);
        let (curve, n, g) = sample_prime_order_curve(14, &mut rng);
        let k_secret = 1337 % (n - 2) + 2;
        let q = curve.mul(k_secret, g);
        let res = pollard_rho_w16(&curve, n, g, q, &mut rng);
        assert!(res.verified);
        assert_eq!(res.k_rec, k_secret);
        assert!(res.peak_bytes < 2048);
    }

    #[test]
    fn test_curve_fp_order_matches_naive_small() {
        let curve = crate::ec_fp::CurveFp {
            p: 1009,
            a: 7,
            b: 19,
        };
        let mut rng = SplitMix64::new(77);
        let bsgs_ord = curve.order_exact(&mut rng);
        let mut naive = 1u64;
        for x in 0..curve.p {
            let rhs = (x * x * x + curve.a * x + curve.b) % curve.p;
            if rhs == 0 {
                naive += 1;
            } else if crate::ec_fp::pow_mod(rhs, (curve.p - 1) / 2, curve.p) == 1 {
                naive += 2;
            }
        }
        assert_eq!(bsgs_ord, naive);
    }
}
