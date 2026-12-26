#![forbid(unsafe_code)]

mod ec;
mod field;
mod gs;
mod stats;

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use ec::{check_ag_w_split_rank, generate_prime_order_curve, pollard_rho_w16_neg, Curve, Point};
use field::{
    inv_mod, lagrange_interpolate_fp, mul_mod, poly_eval, poly_trim, sample_prime, SplitMix64,
};
use gs::{berlekamp_welch_decode, guruswami_sudan_decode};
use stats::{binary_mi_miller_madow_bits, binary_roc_auc, ols_log2_with_bootstrap, OlsFit};

const MASTER_SEED: u64 = 0x4753_5f4a_4f48_4e53;

#[derive(Clone, Debug)]
struct RsGeometry {
    n: usize,
    k: usize,
    t_unique: usize,
    t_sudan: usize,
    t_gs2: usize,
}

const PANEL1_GEOMS: [RsGeometry; 6] = [
    RsGeometry { n: 24, k: 2, t_unique: 10, t_sudan: 17, t_gs2: 18 },
    RsGeometry { n: 32, k: 2, t_unique: 14, t_sudan: 24, t_gs2: 25 },
    RsGeometry { n: 32, k: 3, t_unique: 13, t_sudan: 21, t_gs2: 22 },
    RsGeometry { n: 32, k: 4, t_unique: 13, t_sudan: 19, t_gs2: 20 },
    RsGeometry { n: 40, k: 3, t_unique: 17, t_sudan: 28, t_gs2: 29 },
    RsGeometry { n: 40, k: 4, t_unique: 17, t_sudan: 25, t_gs2: 27 },
];

fn sample_distinct_xs(n: usize, p: u64, rng: &mut SplitMix64) -> Vec<u64> {
    let mut xs = Vec::with_capacity(n);
    while xs.len() < n {
        let x = rng.gen_range(p);
        if !xs.contains(&x) {
            xs.push(x);
        }
    }
    xs
}

fn corrupt_evals(
    xs: &[u64],
    f: &[u64],
    t: usize,
    p: u64,
    rng: &mut SplitMix64,
) -> Vec<(u64, u64)> {
    let n = xs.len();
    let mut idxs: Vec<usize> = (0..n).collect();
    // Fisher-Yates shuffle
    for i in (1..n).rev() {
        let j = rng.gen_range((i + 1) as u64) as usize;
        idxs.swap(i, j);
    }
    let mut is_corrupt = vec![false; n];
    for &idx in idxs.iter().take(t) {
        is_corrupt[idx] = true;
    }
    let mut pts = Vec::with_capacity(n);
    for (i, &x) in xs.iter().enumerate() {
        let true_y = poly_eval(f, x, p);
        let y = if is_corrupt[i] {
            let delta = 1 + rng.gen_range(p - 1);
            (true_y + delta) % p
        } else {
            true_y
        };
        pts.push((x, y));
    }
    pts
}

#[derive(Clone, Debug, PartialEq)]
struct Panel1Row {
    idx: usize,
    bits: u32,
    p: u64,
    n: usize,
    k: usize,
    t_bw_radius: usize,
    t_unique: usize,
    t_sudan: usize,
    t_gs2: usize,
    corrupt_frac_gs2: f64,
    unique_bw_ok: bool,
    unique_sudan_ok: bool,
    unique_gs2_ok: bool,
    unique_gs2_list_len: usize,
    sudan_regime_m1_ok: bool,
    sudan_regime_m2_ok: bool,
    sudan_regime_bw_ok: bool,
    gs2_regime_m2_ok: bool,
    gs2_regime_m2_list_len: usize,
    gs2_regime_bw_ok: bool,
    gs2_field_ops: u64,
    bw_field_ops: u64,
}

fn run_panel1_instance(idx: usize, bits: u32, p: u64, geom: &RsGeometry) -> Panel1Row {
    let mut rng = SplitMix64::from_domain(MASTER_SEED, 1, bits as u64, (geom.n * 16 + geom.k) as u64, idx as u64);
    let mut f = vec![0u64; geom.k];
    for c in &mut f {
        *c = rng.gen_range(p);
    }
    if f[geom.k - 1] == 0 {
        f[geom.k - 1] = 1 + rng.gen_range(p - 1);
    }
    poly_trim(&mut f);

    let xs = sample_distinct_xs(geom.n, p, &mut rng);

    // 1. Unique regime
    let pts_uniq = corrupt_evals(&xs, &f, geom.t_unique, p, &mut rng);
    let (bw_u, _) = berlekamp_welch_decode(&pts_uniq, geom.k, p);
    let sudan_u = guruswami_sudan_decode(&pts_uniq, geom.k, 1, geom.n - geom.t_unique, p, &mut rng);
    let gs2_u = guruswami_sudan_decode(&pts_uniq, geom.k, 2, geom.n - geom.t_unique, p, &mut rng);

    // 2. Beyond-unique Sudan m=1 regime
    let pts_sud = corrupt_evals(&xs, &f, geom.t_sudan, p, &mut rng);
    let (bw_s, _) = berlekamp_welch_decode(&pts_sud, geom.k, p);
    let sudan_s = guruswami_sudan_decode(&pts_sud, geom.k, 1, geom.n - geom.t_sudan, p, &mut rng);
    let gs2_s = guruswami_sudan_decode(&pts_sud, geom.k, 2, geom.n - geom.t_sudan, p, &mut rng);

    // 3. Beyond-unique GS m=2 regime
    let pts_gs2 = corrupt_evals(&xs, &f, geom.t_gs2, p, &mut rng);
    let (bw_g, bw_ops) = berlekamp_welch_decode(&pts_gs2, geom.k, p);
    let gs2_g = guruswami_sudan_decode(&pts_gs2, geom.k, 2, geom.n - geom.t_gs2, p, &mut rng);
    debug_assert_eq!(gs2_g.tau_min, geom.n - geom.t_gs2);
    debug_assert_eq!(gs2_g.t_max, geom.t_gs2);

    Panel1Row {
        idx,
        bits,
        p,
        n: geom.n,
        k: geom.k,
        t_bw_radius: (geom.n - geom.k) / 2,
        t_unique: geom.t_unique,
        t_sudan: geom.t_sudan,
        t_gs2: geom.t_gs2,
        corrupt_frac_gs2: (geom.t_gs2 as f64) / (geom.n as f64),
        unique_bw_ok: bw_u.as_deref() == Some(f.as_slice()),
        unique_sudan_ok: sudan_u.filtered_list.contains(&f) && sudan_u.filtered_list.len() == 1,
        unique_gs2_ok: gs2_u.filtered_list.contains(&f) && gs2_u.filtered_list.len() == 1,
        unique_gs2_list_len: gs2_u.filtered_list.len(),
        sudan_regime_m1_ok: sudan_s.filtered_list.contains(&f),
        sudan_regime_m2_ok: gs2_s.filtered_list.contains(&f),
        sudan_regime_bw_ok: bw_s.as_deref() == Some(f.as_slice()),
        gs2_regime_m2_ok: gs2_g.filtered_list.contains(&f),
        gs2_regime_m2_list_len: gs2_g.filtered_list.len(),
        gs2_regime_bw_ok: bw_g.as_deref() == Some(f.as_slice()),
        gs2_field_ops: gs2_g.field_ops,
        bw_field_ops: bw_ops,
    }
}

struct Panel1Summary {
    rows: Vec<Panel1Row>,
    unique_bw_hits: usize,
    unique_sudan_hits: usize,
    unique_gs2_hits: usize,
    sudan_m1_hits: usize,
    sudan_m2_hits: usize,
    sudan_bw_hits: usize,
    gs2_m2_hits: usize,
    gs2_bw_hits: usize,
    gs2_max_list_len: usize,
    gs2_ols_vs_p: OlsFit,
}

fn run_panel1() -> Panel1Summary {
    let mut rows = Vec::with_capacity(48);
    let mut idx = 0usize;
    for &bits in &[12u32, 14, 16, 18] {
        let mut p_rng = SplitMix64::from_domain(MASTER_SEED, 10, bits as u64, 1000003 & 0xffff, 0);
        let mut used = Vec::new();
        for _ in 0..2 {
            let p = sample_prime(bits, &mut p_rng, &used);
            used.push(p);
            for geom in &PANEL1_GEOMS {
                rows.push(run_panel1_instance(idx, bits, p, geom));
                idx += 1;
            }
        }
    }
    let unique_bw_hits = rows.iter().filter(|r| r.unique_bw_ok).count();
    let unique_sudan_hits = rows.iter().filter(|r| r.unique_sudan_ok).count();
    let unique_gs2_hits = rows.iter().filter(|r| r.unique_gs2_ok).count();
    let sudan_m1_hits = rows.iter().filter(|r| r.sudan_regime_m1_ok).count();
    let sudan_m2_hits = rows.iter().filter(|r| r.sudan_regime_m2_ok).count();
    let sudan_bw_hits = rows.iter().filter(|r| r.sudan_regime_bw_ok).count();
    let gs2_m2_hits = rows.iter().filter(|r| r.gs2_regime_m2_ok).count();
    let gs2_bw_hits = rows.iter().filter(|r| r.gs2_regime_bw_ok).count();
    let gs2_max_list_len = rows.iter().map(|r| r.gs2_regime_m2_list_len).max().unwrap_or(0);

    let xs: Vec<f64> = rows.iter().map(|r| r.p as f64).collect();
    let ys: Vec<f64> = rows.iter().map(|r| r.gs2_field_ops as f64).collect();
    let gs2_ols_vs_p = ols_log2_with_bootstrap(&xs, &ys, 1000, 9000011);

    Panel1Summary {
        rows,
        unique_bw_hits,
        unique_sudan_hits,
        unique_gs2_hits,
        sudan_m1_hits,
        sudan_m2_hits,
        sudan_bw_hits,
        gs2_m2_hits,
        gs2_bw_hits,
        gs2_max_list_len,
        gs2_ols_vs_p,
    }
}

#[derive(Clone, Debug)]
struct Panel2Row {
    idx: usize,
    bits: u32,
    p: u64,
    add_dlp_gs_ok: bool,
    add_dlp_bw_ok: bool,
    add_dlp_list_len: usize,
    add_dlp_ops: u64,
    quad_gs_ok: bool,
    quad_bw_ok: bool,
    quad_list_len: usize,
    quad_ops: u64,
}

struct Panel2Summary {
    rows: Vec<Panel2Row>,
    add_gs_hits: usize,
    add_bw_hits: usize,
    quad_gs_hits: usize,
    quad_bw_hits: usize,
    add_ols_vs_p: OlsFit,
    quad_ols_vs_p: OlsFit,
}

fn run_panel2() -> Panel2Summary {
    let n_queries = 32usize;
    let t_corrupt = 21usize;
    let tau_valid = n_queries - t_corrupt; // 11
    let mut rows = Vec::with_capacity(24);
    let mut idx = 0usize;

    for &bits in &[12u32, 14, 16, 18] {
        let mut p_rng = SplitMix64::from_domain(MASTER_SEED, 20, bits as u64, 2000003 & 0xffff, 0);
        let mut used = Vec::new();
        for trial in 0..6u64 {
            let p = sample_prime(bits, &mut p_rng, &used);
            used.push(p);
            let mut rng = SplitMix64::from_domain(MASTER_SEED, 2, bits as u64, trial, idx as u64);

            // 1. F_p^+ additive DLP: generator g != 0, secret scalar s, target h = g*s mod p,
            // oracle f(x) = g^{-1} * x mod p (k = 2) corrupted at 21/32 = 65.625%.
            let g = 1 + rng.gen_range(p - 1);
            let g_inv = inv_mod(g, p).unwrap();
            let secret_s = 1 + rng.gen_range(p - 1);
            let target_h = mul_mod(g, secret_s, p);
            let mut f_add = vec![0u64, g_inv];
            poly_trim(&mut f_add);
            let xs1 = sample_distinct_xs(n_queries, p, &mut rng);
            let pts1 = corrupt_evals(&xs1, &f_add, t_corrupt, p, &mut rng);
            let gs1 = guruswami_sudan_decode(&pts1, 2, 2, tau_valid, p, &mut rng);
            let (bw1, _) = berlekamp_welch_decode(&pts1, 2, p);
            let add_gs_ok = gs1
                .filtered_list
                .iter()
                .any(|cand| poly_eval(cand, target_h, p) == secret_s && mul_mod(g, poly_eval(cand, target_h, p), p) == target_h);
            let add_bw_ok = bw1
                .as_ref()
                .map(|cand| poly_eval(cand, target_h, p) == secret_s)
                .unwrap_or(false);

            // 2. Quadratic oracle f(x) = c0 + c1*x + c2*x^2 (k = 3) corrupted at 21/32 = 65.625%.
            let c0 = rng.gen_range(p);
            let c1 = rng.gen_range(p);
            let c2 = 1 + rng.gen_range(p - 1);
            let f_quad = vec![c0, c1, c2];
            let xs2 = sample_distinct_xs(n_queries, p, &mut rng);
            let pts2 = corrupt_evals(&xs2, &f_quad, t_corrupt, p, &mut rng);
            let gs2 = guruswami_sudan_decode(&pts2, 3, 2, tau_valid, p, &mut rng);
            let (bw2, _) = berlekamp_welch_decode(&pts2, 3, p);
            let quad_gs_ok = gs2.filtered_list.contains(&f_quad);
            let quad_bw_ok = bw2.as_deref() == Some(f_quad.as_slice());

            rows.push(Panel2Row {
                idx,
                bits,
                p,
                add_dlp_gs_ok: add_gs_ok,
                add_dlp_bw_ok: add_bw_ok,
                add_dlp_list_len: gs1.filtered_list.len(),
                add_dlp_ops: gs1.field_ops,
                quad_gs_ok,
                quad_bw_ok,
                quad_list_len: gs2.filtered_list.len(),
                quad_ops: gs2.field_ops,
            });
            idx += 1;
        }
    }

    let add_gs_hits = rows.iter().filter(|r| r.add_dlp_gs_ok).count();
    let add_bw_hits = rows.iter().filter(|r| r.add_dlp_bw_ok).count();
    let quad_gs_hits = rows.iter().filter(|r| r.quad_gs_ok).count();
    let quad_bw_hits = rows.iter().filter(|r| r.quad_bw_ok).count();

    let xs: Vec<f64> = rows.iter().map(|r| r.p as f64).collect();
    let y_add: Vec<f64> = rows.iter().map(|r| r.add_dlp_ops as f64).collect();
    let y_quad: Vec<f64> = rows.iter().map(|r| r.quad_ops as f64).collect();
    let add_ols_vs_p = ols_log2_with_bootstrap(&xs, &y_add, 1000, 9000012);
    let quad_ols_vs_p = ols_log2_with_bootstrap(&xs, &y_quad, 1000, 9000013);

    Panel2Summary {
        rows,
        add_gs_hits,
        add_bw_hits,
        quad_gs_hits,
        quad_bw_hits,
        add_ols_vs_p,
        quad_ols_vs_p,
    }
}

#[derive(Clone, Debug)]
struct RateSweepPoint {
    n: usize,
    k: usize,
    rate: f64,
    unique_frac: f64,
    johnson_frac: f64,
}

#[derive(Clone, Debug)]
struct ExhaustivePdlpRow {
    idx: usize,
    bits: u32,
    p: u64,
    order: u64,
    m_distinct_x: usize,
    pdlp_degree: usize,
    k_eff: usize,
    exact_eval_verified: bool,
    johnson_radius_float: f64,
    johnson_radius_floor: usize,
}

#[derive(Clone, Debug, PartialEq)]
struct ColdCurveProbeRow {
    idx: usize,
    bits: u32,
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    sudan_nontrivial_hits: usize,
    gs2_nontrivial_hits: usize,
    gs2_max_agreement: usize,
    gs2_raw_roots_total: usize,
    heldout_exact_hits: usize,
    heldout_total: usize,
    ag_w2_rank_at_3: usize,
    ag_w2_rank_at_4: usize,
    ag_w2_johnson_n33: f64,
    ag_w2_johnson_sqrtn: f64,
    ag_w2_in_johnson: bool,
    ag_w3_rank_at_4: usize,
    ag_w3_rank_at_5: usize,
    ag_w3_johnson_n33: f64,
    ag_w3_johnson_sqrtn: f64,
    ag_w3_in_johnson: bool,
}

struct Panel3Summary {
    rate_sweep: Vec<RateSweepPoint>,
    exhaustive_rows: Vec<ExhaustivePdlpRow>,
    exhaustive_deg_ge_m_minus_2: usize,
    exhaustive_zero_johnson: usize,
    cold_curves: Vec<Curve>,
    cold_rows: Vec<ColdCurveProbeRow>,
    total_gs_runs: usize,
    total_sudan_nontrivial_hits: usize,
    total_gs2_nontrivial_hits: usize,
    pooled_heldout_exact_rate: f64,
    pooled_auc_msb: f64,
    pooled_mi_bc_bits: f64,
    ag_w2_rank_drop_exact: usize,
    ag_w2_over_full_rank: usize,
    ag_w2_in_johnson_count: usize,
    ag_w3_rank_drop_exact: usize,
    ag_w3_over_full_rank: usize,
    ag_w3_in_johnson_count: usize,
}

fn probe_single_cold_curve(
    idx: usize,
    curve: &Curve,
    collect_heldout: bool,
    auc_pairs: &mut Vec<(f64, bool)>,
    mi_table: &mut [[u64; 2]; 2],
) -> ColdCurveProbeRow {
    let mut rng = SplitMix64::from_domain(MASTER_SEED, 32, curve.bits as u64, 3000017 & 0xffff, idx as u64);
    let n_sample = 32usize;
    let mut sudan_nontrivial_hits = 0usize;
    let mut gs2_nontrivial_hits = 0usize;
    let mut gs2_max_agreement = 0usize;
    let mut gs2_raw_roots_total = 0usize;
    let mut last_lin_poly: Vec<u64> = vec![0, 1];

    for trial in 0..10usize {
        let mut pts: Vec<(u64, u64)> = Vec::with_capacity(n_sample);
        let mut seen_x: Vec<u64> = Vec::with_capacity(n_sample);
        while pts.len() < n_sample {
            let k_val = 1 + rng.gen_range(curve.order - 1);
            let q = curve.mul_scalar(k_val, curve.generator);
            if let Point::Affine(x, y) = q {
                let ny = if y == 0 { 0 } else { curve.p - y };
                let canon_k = if ny < y { curve.order - k_val } else { k_val };
                if !seen_x.contains(&x) {
                    seen_x.push(x);
                    pts.push((x, canon_k % curve.p));
                }
            }
        }
        if trial == 0 {
            // Interpolate a degree-1 (2-point) baseline predictor from the cold window for held-out AUC/MI
            let (poly2, _) = lagrange_interpolate_fp(&pts[0..2], curve.p);
            last_lin_poly = poly2;
        }
        for &k in &[2usize, 3, 4] {
            let s_res = guruswami_sudan_decode(&pts, k, 1, k + 1, curve.p, &mut rng);
            if !s_res.filtered_list.is_empty() {
                sudan_nontrivial_hits += 1;
            }
            let g_res = guruswami_sudan_decode(&pts, k, 2, k + 1, curve.p, &mut rng);
            gs2_raw_roots_total += g_res.all_roots.len();
            if g_res.max_agreement_any_root > gs2_max_agreement {
                gs2_max_agreement = g_res.max_agreement_any_root;
            }
            if !g_res.filtered_list.is_empty() {
                gs2_nontrivial_hits += 1;
            }
        }
    }

    // Held-out out-of-sample evaluation (2,000 cold points per curve)
    let heldout_total = 2000usize;
    let mut heldout_exact_hits = 0usize;
    let half_n = curve.order / 2;
    let half_p = curve.p / 2;
    for _ in 0..heldout_total {
        let k_val = 1 + rng.gen_range(curve.order - 1);
        let q = curve.mul_scalar(k_val, curve.generator);
        if let Point::Affine(x, y) = q {
            let ny = if y == 0 { 0 } else { curve.p - y };
            let canon_k = if ny < y { curve.order - k_val } else { k_val };
            let pred = poly_eval(&last_lin_poly, x, curve.p);
            if pred == (canon_k % curve.p) {
                heldout_exact_hits += 1;
            }
            if collect_heldout {
                let true_msb = canon_k > (half_n / 2); // canonical k in [1, (N-1)/2], split at midpoint
                let pred_msb = pred > half_p;
                let score = (pred as f64) / (curve.p as f64);
                auc_pairs.push((score, true_msb));
                mi_table[usize::from(pred_msb)][usize::from(true_msb)] += 1;
            }
        }
    }

    // Panel 3C: Elliptic AG-code w-split beyond-Johnson check (w = 2, 3)
    // Sample distinct points P_1, P_2, P_3 with distinct x-coordinates for planted splits.
    let mut fb_pts: Vec<Point> = Vec::with_capacity(4);
    let mut fb_xs: Vec<u64> = Vec::with_capacity(4);
    while fb_pts.len() < 4 {
        let k_val = 1 + rng.gen_range(curve.order - 1);
        let pt = curve.mul_scalar(k_val, curve.generator);
        if let Point::Affine(x, _) = pt {
            if !fb_xs.contains(&x) {
                fb_xs.push(x);
                fb_pts.push(pt);
            }
        }
    }
    let q_w2 = curve.add(fb_pts[0], fb_pts[1]);
    let (ag_w2_rank_at_3, ag_w2_rank_at_4) = check_ag_w_split_rank(curve, &fb_pts[0..2], q_w2, 2);

    let q_w3 = curve.add(q_w2, fb_pts[2]);
    let (ag_w3_rank_at_4, ag_w3_rank_at_5) = check_ag_w_split_rank(curve, &fb_pts[0..3], q_w3, 3);

    let n33 = 33.0f64;
    let n_sqrtn = ((curve.order as f64).sqrt().floor() + 1.0).max(33.0);
    let ag_w2_johnson_n33 = n33 - (n33 * (n33 - 3.0)).sqrt();
    let ag_w2_johnson_sqrtn = n_sqrtn - (n_sqrtn * (n_sqrtn - 3.0)).sqrt();
    let ag_w2_in_johnson = ag_w2_johnson_n33 >= 3.0 || ag_w2_johnson_sqrtn >= 3.0;

    let ag_w3_johnson_n33 = n33 - (n33 * (n33 - 4.0)).sqrt();
    let ag_w3_johnson_sqrtn = n_sqrtn - (n_sqrtn * (n_sqrtn - 4.0)).sqrt();
    let ag_w3_in_johnson = ag_w3_johnson_n33 >= 4.0 || ag_w3_johnson_sqrtn >= 4.0;

    ColdCurveProbeRow {
        idx,
        bits: curve.bits,
        p: curve.p,
        a: curve.a,
        b: curve.b,
        order: curve.order,
        sudan_nontrivial_hits,
        gs2_nontrivial_hits,
        gs2_max_agreement,
        gs2_raw_roots_total,
        heldout_exact_hits,
        heldout_total,
        ag_w2_rank_at_3,
        ag_w2_rank_at_4,
        ag_w2_johnson_n33,
        ag_w2_johnson_sqrtn,
        ag_w2_in_johnson,
        ag_w3_rank_at_4,
        ag_w3_rank_at_5,
        ag_w3_johnson_n33,
        ag_w3_johnson_sqrtn,
        ag_w3_in_johnson,
    }
}

fn run_panel3() -> Panel3Summary {
    // 3A.1 Rate sweep
    let n_rate = 100usize;
    let rate_sweep: Vec<RateSweepPoint> = [10usize, 25, 50, 75, 90, 99]
        .iter()
        .map(|&k| {
            let r = (k as f64) / (n_rate as f64);
            RateSweepPoint {
                n: n_rate,
                k,
                rate: r,
                unique_frac: 0.5 * (1.0 - r),
                johnson_frac: 1.0 - r.sqrt(),
            }
        })
        .collect();

    // 3A.2 Exhaustive 16 prime-order curves (8b..10b) exact P_DLP(x) interpolation
    let mut exhaustive_rows = Vec::with_capacity(16);
    let mut ex_idx = 0usize;
    for &(bits, count) in &[(8u32, 5usize), (9, 6), (10, 5)] {
        let mut rng = SplitMix64::from_domain(MASTER_SEED, 30, bits as u64, 3000017 & 0xffff, 0);
        let mut used_p = Vec::new();
        for _ in 0..count {
            let curve = generate_prime_order_curve(bits, &mut rng, &mut used_p);
            let m_distinct = ((curve.order - 1) / 2) as usize;
            let mut pts: Vec<(u64, u64)> = Vec::with_capacity(m_distinct);
            let mut cur = curve.generator;
            for k_val in 1..curve.order {
                if let Point::Affine(x, y) = cur {
                    let ny = if y == 0 { 0 } else { curve.p - y };
                    if y < ny {
                        pts.push((x, k_val % curve.p));
                    }
                }
                cur = curve.add(cur, curve.generator);
            }
            assert_eq!(pts.len(), m_distinct);
            let (coeffs, deg) = lagrange_interpolate_fp(&pts, curve.p);
            let exact_eval_verified = pts
                .iter()
                .all(|&(x, y)| poly_eval(&coeffs, x, curve.p) == y);
            let k_eff = deg + 1;
            let m_f = m_distinct as f64;
            let j_float = m_f - (m_f * (k_eff as f64)).sqrt();
            let j_floor = if j_float <= 0.0 { 0 } else { j_float.floor() as usize };

            exhaustive_rows.push(ExhaustivePdlpRow {
                idx: ex_idx,
                bits,
                p: curve.p,
                order: curve.order,
                m_distinct_x: m_distinct,
                pdlp_degree: deg,
                k_eff,
                exact_eval_verified,
                johnson_radius_float: j_float,
                johnson_radius_floor: j_floor,
            });
            ex_idx += 1;
        }
    }
    let exhaustive_deg_ge_m_minus_2 = exhaustive_rows
        .iter()
        .filter(|r| r.pdlp_degree + 2 >= r.m_distinct_x)
        .count();
    let exhaustive_zero_johnson = exhaustive_rows
        .iter()
        .filter(|r| r.johnson_radius_floor == 0)
        .count();

    // 3B & 3C: 28 cold prime-order curves (12..18b, 7 per bit)
    let mut cold_curves = Vec::with_capacity(28);
    for &bits in &[12u32, 14, 16, 18] {
        let mut rng = SplitMix64::from_domain(MASTER_SEED, 31, bits as u64, 3000017 & 0xffff, 0);
        let mut used_p = Vec::new();
        for _ in 0..7 {
            cold_curves.push(generate_prime_order_curve(bits, &mut rng, &mut used_p));
        }
    }

    let mut cold_rows = Vec::with_capacity(28);
    let mut auc_pairs: Vec<(f64, bool)> = Vec::with_capacity(28 * 2000);
    let mut mi_table = [[0u64; 2]; 2];
    for (idx, curve) in cold_curves.iter().enumerate() {
        cold_rows.push(probe_single_cold_curve(
            idx,
            curve,
            true,
            &mut auc_pairs,
            &mut mi_table,
        ));
    }

    let total_gs_runs = cold_rows.len() * 10;
    let total_sudan_nontrivial_hits: usize = cold_rows.iter().map(|r| r.sudan_nontrivial_hits).sum();
    let total_gs2_nontrivial_hits: usize = cold_rows.iter().map(|r| r.gs2_nontrivial_hits).sum();
    let total_exact: usize = cold_rows.iter().map(|r| r.heldout_exact_hits).sum();
    let total_held: usize = cold_rows.iter().map(|r| r.heldout_total).sum();
    let pooled_heldout_exact_rate = (total_exact as f64) / (total_held as f64);
    let pooled_auc_msb = binary_roc_auc(&auc_pairs);
    let pooled_mi_bc_bits = binary_mi_miller_madow_bits(mi_table);

    let ag_w2_rank_drop_exact = cold_rows.iter().filter(|r| r.ag_w2_rank_at_3 == 2).count();
    let ag_w2_over_full_rank = cold_rows.iter().filter(|r| r.ag_w2_rank_at_4 == 3).count();
    let ag_w2_in_johnson_count = cold_rows.iter().filter(|r| r.ag_w2_in_johnson).count();
    let ag_w3_rank_drop_exact = cold_rows.iter().filter(|r| r.ag_w3_rank_at_4 == 3).count();
    let ag_w3_over_full_rank = cold_rows.iter().filter(|r| r.ag_w3_rank_at_5 == 4).count();
    let ag_w3_in_johnson_count = cold_rows.iter().filter(|r| r.ag_w3_in_johnson).count();

    Panel3Summary {
        rate_sweep,
        exhaustive_rows,
        exhaustive_deg_ge_m_minus_2,
        exhaustive_zero_johnson,
        cold_curves,
        cold_rows,
        total_gs_runs,
        total_sudan_nontrivial_hits,
        total_gs2_nontrivial_hits,
        pooled_heldout_exact_rate,
        pooled_auc_msb,
        pooled_mi_bc_bits,
        ag_w2_rank_drop_exact,
        ag_w2_over_full_rank,
        ag_w2_in_johnson_count,
        ag_w3_rank_drop_exact,
        ag_w3_over_full_rank,
        ag_w3_in_johnson_count,
    }
}

#[derive(Clone, Debug)]
struct Panel4RhoCurveRow {
    idx: usize,
    bits: u32,
    order: u64,
    verified_solves: usize,
    total_solves: usize,
    mean_group_ops: f64,
    mean_s_norm: f64,
    total_restarts: u32,
    censored: usize,
}

struct Panel4Summary {
    rho_rows: Vec<Panel4RhoCurveRow>,
    rho_verified_total: usize,
    rho_total_solves: usize,
    rho_censored_total: usize,
    rho_mean_s_norm: f64,
    rho_ols_vs_n: OlsFit,
}

fn run_panel4(cold_curves: &[Curve]) -> Panel4Summary {
    let mut rho_rows = Vec::with_capacity(cold_curves.len());
    let mut xs_n = Vec::with_capacity(cold_curves.len());
    let mut ys_ops = Vec::with_capacity(cold_curves.len());

    for (idx, curve) in cold_curves.iter().enumerate() {
        let mut t_rng = SplitMix64::from_domain(MASTER_SEED, 40, curve.bits as u64, 4000037 & 0xffff, idx as u64);
        let mut verified = 0usize;
        let mut censored = 0usize;
        let mut sum_ops = 0u64;
        let mut total_restarts = 0u32;

        for seed_i in 0..4u64 {
            let secret_k = 1 + t_rng.gen_range(curve.order - 1);
            let target_q = curve.mul_scalar(secret_k, curve.generator);
            let walk_seed = MASTER_SEED ^ (41u64 << 48) ^ ((idx as u64) << 16) ^ seed_i;
            let res = pollard_rho_w16_neg(curve, target_q, walk_seed, 200_000);
            if res.verified && res.recovered_k == Some(secret_k) {
                verified += 1;
            }
            if res.censored {
                censored += 1;
            }
            sum_ops += res.group_ops;
            total_restarts += res.restarts;
        }
        let mean_ops = (sum_ops as f64) / 4.0;
        let s_norm = mean_ops / (curve.order as f64).sqrt();
        xs_n.push(curve.order as f64);
        ys_ops.push(mean_ops);
        rho_rows.push(Panel4RhoCurveRow {
            idx,
            bits: curve.bits,
            order: curve.order,
            verified_solves: verified,
            total_solves: 4,
            mean_group_ops: mean_ops,
            mean_s_norm: s_norm,
            total_restarts,
            censored,
        });
    }

    let rho_verified_total: usize = rho_rows.iter().map(|r| r.verified_solves).sum();
    let rho_total_solves: usize = rho_rows.iter().map(|r| r.total_solves).sum();
    let rho_censored_total: usize = rho_rows.iter().map(|r| r.censored).sum();
    let rho_mean_s_norm =
        rho_rows.iter().map(|r| r.mean_s_norm).sum::<f64>() / (rho_rows.len() as f64);
    let rho_ols_vs_n = ols_log2_with_bootstrap(&xs_n, &ys_ops, 1000, 9000014);

    Panel4Summary {
        rho_rows,
        rho_verified_total,
        rho_total_solves,
        rho_censored_total,
        rho_mean_s_norm,
        rho_ols_vs_n,
    }
}

fn fmt_ols(f: &OlsFit) -> String {
    format!(
        "{{\"slope\": {:.6}, \"intercept\": {:.6}, \"r2\": {:.6}, \"ci_low\": {:.6}, \"ci_high\": {:.6}, \"n\": {}}}",
        f.slope, f.intercept, f.r2, f.ci_low, f.ci_high, f.n
    )
}

fn build_json(
    p1: &Panel1Summary,
    p2: &Panel2Summary,
    p3: &Panel3Summary,
    p4: &Panel4Summary,
    replay_ok: bool,
    wall_s: f64,
) -> String {
    let mut s = String::with_capacity(65536);
    s.push_str("{\n");
    s.push_str("  \"study\": \"PRIME-GURUSWAMI-SUDAN-LIST-DECODING-JOHNSON-EC-WALL-20261225\",\n");
    s.push_str("  \"exp_id\": \"EXP-PGRS-001\",\n");
    s.push_str(&format!("  \"replay_bit_identical\": {},\n", replay_ok));
    s.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));

    // Panel 1
    s.push_str("  \"panel_1\": {\n");
    s.push_str(&format!("    \"total_instances\": {},\n", p1.rows.len()));
    s.push_str(&format!("    \"unique_bw_hits\": {},\n", p1.unique_bw_hits));
    s.push_str(&format!("    \"unique_sudan_hits\": {},\n", p1.unique_sudan_hits));
    s.push_str(&format!("    \"unique_gs2_hits\": {},\n", p1.unique_gs2_hits));
    s.push_str(&format!("    \"sudan_regime_m1_hits\": {},\n", p1.sudan_m1_hits));
    s.push_str(&format!("    \"sudan_regime_m2_hits\": {},\n", p1.sudan_m2_hits));
    s.push_str(&format!("    \"sudan_regime_bw_hits\": {},\n", p1.sudan_bw_hits));
    s.push_str(&format!("    \"gs2_regime_m2_hits\": {},\n", p1.gs2_m2_hits));
    s.push_str(&format!("    \"gs2_regime_bw_hits\": {},\n", p1.gs2_bw_hits));
    s.push_str(&format!("    \"gs2_max_list_len\": {},\n", p1.gs2_max_list_len));
    s.push_str(&format!("    \"gs2_ols_vs_p\": {},\n", fmt_ols(&p1.gs2_ols_vs_p)));
    s.push_str("    \"rows\": [\n");
    for (i, r) in p1.rows.iter().enumerate() {
        let comma = if i + 1 < p1.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"n\": {}, \"k\": {}, \"t_bw_radius\": {}, \"t_unique\": {}, \"t_sudan\": {}, \"t_gs2\": {}, \"corrupt_frac_gs2\": {:.6}, \"unique_bw_ok\": {}, \"unique_sudan_ok\": {}, \"unique_gs2_ok\": {}, \"unique_gs2_list_len\": {}, \"sudan_m1_ok\": {}, \"sudan_m2_ok\": {}, \"sudan_bw_ok\": {}, \"gs2_m2_ok\": {}, \"gs2_m2_list_len\": {}, \"gs2_bw_ok\": {}, \"gs2_field_ops\": {}, \"bw_field_ops\": {}}}{}\n",
            r.idx, r.bits, r.p, r.n, r.k, r.t_bw_radius, r.t_unique, r.t_sudan, r.t_gs2,
            r.corrupt_frac_gs2, r.unique_bw_ok, r.unique_sudan_ok, r.unique_gs2_ok,
            r.unique_gs2_list_len, r.sudan_regime_m1_ok, r.sudan_regime_m2_ok, r.sudan_regime_bw_ok,
            r.gs2_regime_m2_ok, r.gs2_regime_m2_list_len, r.gs2_regime_bw_ok,
            r.gs2_field_ops, r.bw_field_ops, comma
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 2
    s.push_str("  \"panel_2\": {\n");
    s.push_str(&format!("    \"total_primes\": {},\n", p2.rows.len()));
    s.push_str("    \"n_queries\": 32,\n    \"t_corrupt\": 21,\n    \"tau_valid\": 11,\n");
    s.push_str(&format!("    \"add_dlp_gs_hits\": {},\n", p2.add_gs_hits));
    s.push_str(&format!("    \"add_dlp_bw_hits\": {},\n", p2.add_bw_hits));
    s.push_str(&format!("    \"quad_gs_hits\": {},\n", p2.quad_gs_hits));
    s.push_str(&format!("    \"quad_bw_hits\": {},\n", p2.quad_bw_hits));
    s.push_str(&format!("    \"add_ols_vs_p\": {},\n", fmt_ols(&p2.add_ols_vs_p)));
    s.push_str(&format!("    \"quad_ols_vs_p\": {},\n", fmt_ols(&p2.quad_ols_vs_p)));
    s.push_str("    \"rows\": [\n");
    for (i, r) in p2.rows.iter().enumerate() {
        let comma = if i + 1 < p2.rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"add_gs_ok\": {}, \"add_bw_ok\": {}, \"add_list_len\": {}, \"add_ops\": {}, \"quad_gs_ok\": {}, \"quad_bw_ok\": {}, \"quad_list_len\": {}, \"quad_ops\": {}}}{}\n",
            r.idx, r.bits, r.p, r.add_dlp_gs_ok, r.add_dlp_bw_ok, r.add_dlp_list_len,
            r.add_dlp_ops, r.quad_gs_ok, r.quad_bw_ok, r.quad_list_len, r.quad_ops, comma
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 3
    s.push_str("  \"panel_3\": {\n");
    s.push_str("    \"rate_sweep\": [\n");
    for (i, r) in p3.rate_sweep.iter().enumerate() {
        let comma = if i + 1 < p3.rate_sweep.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"n\": {}, \"k\": {}, \"rate\": {:.4}, \"unique_frac\": {:.6}, \"johnson_frac\": {:.6}}}{}\n",
            r.n, r.k, r.rate, r.unique_frac, r.johnson_frac, comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str(&format!("    \"exhaustive_total\": {},\n", p3.exhaustive_rows.len()));
    s.push_str(&format!("    \"exhaustive_deg_ge_m_minus_2\": {},\n", p3.exhaustive_deg_ge_m_minus_2));
    s.push_str(&format!("    \"exhaustive_zero_johnson\": {},\n", p3.exhaustive_zero_johnson));
    s.push_str("    \"exhaustive_rows\": [\n");
    for (i, r) in p3.exhaustive_rows.iter().enumerate() {
        let comma = if i + 1 < p3.exhaustive_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"order\": {}, \"m_distinct_x\": {}, \"pdlp_degree\": {}, \"k_eff\": {}, \"exact_eval_verified\": {}, \"johnson_radius_float\": {:.6}, \"johnson_radius_floor\": {}}}{}\n",
            r.idx, r.bits, r.p, r.order, r.m_distinct_x, r.pdlp_degree, r.k_eff,
            r.exact_eval_verified, r.johnson_radius_float, r.johnson_radius_floor, comma
        ));
    }
    s.push_str("    ],\n");
    s.push_str(&format!("    \"cold_curves_total\": {},\n", p3.cold_rows.len()));
    s.push_str(&format!("    \"total_gs_runs\": {},\n", p3.total_gs_runs));
    s.push_str(&format!("    \"total_sudan_nontrivial_hits\": {},\n", p3.total_sudan_nontrivial_hits));
    s.push_str(&format!("    \"total_gs2_nontrivial_hits\": {},\n", p3.total_gs2_nontrivial_hits));
    s.push_str(&format!("    \"pooled_heldout_exact_rate\": {:.8},\n", p3.pooled_heldout_exact_rate));
    s.push_str(&format!("    \"pooled_auc_msb\": {:.6},\n", p3.pooled_auc_msb));
    s.push_str(&format!("    \"pooled_mi_bc_bits\": {:.8},\n", p3.pooled_mi_bc_bits));
    s.push_str(&format!("    \"ag_w2_rank_drop_exact\": {},\n", p3.ag_w2_rank_drop_exact));
    s.push_str(&format!("    \"ag_w2_over_full_rank\": {},\n", p3.ag_w2_over_full_rank));
    s.push_str(&format!("    \"ag_w2_in_johnson_count\": {},\n", p3.ag_w2_in_johnson_count));
    s.push_str(&format!("    \"ag_w3_rank_drop_exact\": {},\n", p3.ag_w3_rank_drop_exact));
    s.push_str(&format!("    \"ag_w3_over_full_rank\": {},\n", p3.ag_w3_over_full_rank));
    s.push_str(&format!("    \"ag_w3_in_johnson_count\": {},\n", p3.ag_w3_in_johnson_count));
    s.push_str("    \"cold_rows\": [\n");
    for (i, r) in p3.cold_rows.iter().enumerate() {
        let comma = if i + 1 < p3.cold_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"idx\": {}, \"bits\": {}, \"p\": {}, \"a\": {}, \"b\": {}, \"order\": {}, \"sudan_nontrivial_hits\": {}, \"gs2_nontrivial_hits\": {}, \"gs2_max_agreement\": {}, \"gs2_raw_roots_total\": {}, \"heldout_exact_hits\": {}, \"heldout_total\": {}, \"ag_w2_rank_at_3\": {}, \"ag_w2_rank_at_4\": {}, \"ag_w2_johnson_n33\": {:.6}, \"ag_w2_johnson_sqrtn\": {:.6}, \"ag_w2_in_johnson\": {}, \"ag_w3_rank_at_4\": {}, \"ag_w3_rank_at_5\": {}, \"ag_w3_johnson_n33\": {:.6}, \"ag_w3_johnson_sqrtn\": {:.6}, \"ag_w3_in_johnson\": {}}}{}\n",
            r.idx, r.bits, r.p, r.a, r.b, r.order, r.sudan_nontrivial_hits, r.gs2_nontrivial_hits,
            r.gs2_max_agreement, r.gs2_raw_roots_total, r.heldout_exact_hits, r.heldout_total,
            r.ag_w2_rank_at_3, r.ag_w2_rank_at_4, r.ag_w2_johnson_n33, r.ag_w2_johnson_sqrtn,
            r.ag_w2_in_johnson, r.ag_w3_rank_at_4, r.ag_w3_rank_at_5, r.ag_w3_johnson_n33,
            r.ag_w3_johnson_sqrtn, r.ag_w3_in_johnson, comma
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 4
    s.push_str("  \"panel_4\": {\n");
    s.push_str(&format!("    \"gs_m2_beyond_unique_rs_control\": {{\"verified\": {}, \"total\": {}, \"ols_vs_p\": {}}},\n", p1.gs2_m2_hits, p1.rows.len(), fmt_ols(&p1.gs2_ols_vs_p)));
    s.push_str(&format!("    \"bw_unique_control_past_radius\": {{\"verified\": {}, \"total\": {}}},\n", p1.gs2_bw_hits, p1.rows.len()));
    s.push_str(&format!("    \"noisy_fp_add_gs_control\": {{\"verified\": {}, \"total\": {}, \"ols_vs_p\": {}}},\n", p2.add_gs_hits, p2.rows.len(), fmt_ols(&p2.add_ols_vs_p)));
    s.push_str(&format!("    \"cold_ec_pollard_rho_w16_neg\": {{\"verified\": {}, \"total\": {}, \"censored\": {}, \"mean_s_norm\": {:.6}, \"ols_vs_n\": {}}},\n", p4.rho_verified_total, p4.rho_total_solves, p4.rho_censored_total, p4.rho_mean_s_norm, fmt_ols(&p4.rho_ols_vs_n)));
    s.push_str(&format!("    \"cold_ec_gs_list_decode_probe\": {{\"verified\": {}, \"total\": {}}},\n", p3.total_gs2_nontrivial_hits, p3.cold_rows.len()));
    s.push_str("    \"rho_rows\": [\n");
    for (i, r) in p4.rho_rows.iter().enumerate() {
        let comma = if i + 1 < p4.rho_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"idx\": {}, \"bits\": {}, \"order\": {}, \"verified_solves\": {}, \"total_solves\": {}, \"mean_group_ops\": {:.4}, \"mean_s_norm\": {:.6}, \"total_restarts\": {}, \"censored\": {}}}{}\n",
            r.idx, r.bits, r.order, r.verified_solves, r.total_solves, r.mean_group_ops,
            r.mean_s_norm, r.total_restarts, r.censored, comma
        ));
    }
    s.push_str("    ]\n  }\n");
    s.push_str("}\n");
    s
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut seeds_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--seeds" => {
                i += 1;
                if i < args.len() {
                    seeds_path = Some(PathBuf::from(&args[i]));
                }
            }
            "--out" => {
                i += 1;
                if i < args.len() {
                    out_path = Some(PathBuf::from(&args[i]));
                }
            }
            other => {
                eprintln!("Unknown argument: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    if let Some(sp) = &seeds_path {
        let content = fs::read_to_string(sp).expect("failed to read SEEDS.json");
        assert!(
            content.contains("0x47535f4a4f484e53"),
            "SEEDS.json master_seed mismatch"
        );
    }

    let t0 = Instant::now();
    let p1 = run_panel1();
    let p2 = run_panel2();
    let p3 = run_panel3();
    let p4 = run_panel4(&p3.cold_curves);

    // Independent deterministic replay check on frozen cells
    let replay_p1_idx = 15usize;
    let r1 = &p1.rows[replay_p1_idx];
    let geom_idx = replay_p1_idx % PANEL1_GEOMS.len();
    let r1_replay = run_panel1_instance(replay_p1_idx, r1.bits, r1.p, &PANEL1_GEOMS[geom_idx]);
    let replay_p3_idx = 10usize;
    let mut dummy_auc = Vec::new();
    let mut dummy_mi = [[0u64; 2]; 2];
    let r3_replay = probe_single_cold_curve(
        replay_p3_idx,
        &p3.cold_curves[replay_p3_idx],
        false,
        &mut dummy_auc,
        &mut dummy_mi,
    );
    let replay_ok = (r1 == &r1_replay) && (p3.cold_rows[replay_p3_idx] == r3_replay);
    let wall_s = t0.elapsed().as_secs_f64();

    let json = build_json(&p1, &p2, &p3, &p4, replay_ok, wall_s);
    if let Some(op) = out_path {
        if let Some(parent) = op.parent() {
            fs::create_dir_all(parent).expect("failed to create output dir");
        }
        fs::write(&op, &json).expect("failed to write results.json");
    } else {
        println!("{json}");
    }

    eprintln!(
        "Wave 90B done in {:.3}s | P1: uniq={}/48 GS2={}/48 (BW={}/48, OLS={:.4}) | P2: add={}/24 quad={}/24 (OLS={:.4}) | P3: ex_J0={}/16 cold_GS={}/280 AUC={:.4} MI={:.6} AG_in_J={}/{}/28 | P4: rho={}/112 (OLS={:.4}) | replay={}",
        wall_s,
        p1.unique_gs2_hits,
        p1.gs2_m2_hits,
        p1.gs2_bw_hits,
        p1.gs2_ols_vs_p.slope,
        p2.add_gs_hits,
        p2.quad_gs_hits,
        p2.add_ols_vs_p.slope,
        p3.exhaustive_zero_johnson,
        p3.total_gs2_nontrivial_hits,
        p3.pooled_auc_msb,
        p3.pooled_mi_bc_bits,
        p3.ag_w2_in_johnson_count,
        p3.ag_w3_in_johnson_count,
        p4.rho_verified_total,
        p4.rho_ols_vs_n.slope,
        replay_ok
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{poly_mul, poly_roots_fp};
    use crate::gs::{gs_params, monomial_list, BivPoly};

    #[test]
    fn test_cantor_zassenhaus_roots() {
        let p = 65537u64;
        let mut rng = SplitMix64::new(42);
        let mut ops = 0u64;
        // (y - 3)(y - 17)(y - 12345)(y^2 + 3) where -3 is QNR mod 65537? Check: 3^{(p-1)/2} mod 65537
        let mut poly = vec![1u64];
        for &r in &[0u64, 3, 17, 12345, 50000] {
            let neg_r = if r == 0 { 0 } else { p - r };
            poly = poly_mul(&poly, &[neg_r, 1], p, &mut ops);
        }
        let roots = poly_roots_fp(&poly, p, &mut rng, &mut ops);
        assert_eq!(roots, vec![0, 3, 17, 12345, 50000]);
    }

    #[test]
    fn test_gs_m2_hasse_vanishing_and_beyond_unique() {
        let p = 4099u64;
        let mut rng = SplitMix64::new(1337);
        let f = vec![123u64, 456, 789]; // k = 3
        let xs = sample_distinct_xs(32, p, &mut rng);
        // 22 corruptions out of 32 = 68.75% corruption (unique radius is 14, Sudan m=1 is 21!)
        let pts = corrupt_evals(&xs, &f, 22, p, &mut rng);
        let (bw, _) = berlekamp_welch_decode(&pts, 3, p);
        assert_eq!(bw, None);

        let res = guruswami_sudan_decode(&pts, 3, 2, 10, p, &mut rng);
        assert_eq!(res.tau_min, 10);
        assert_eq!(res.t_max, 22);
        assert!(res.filtered_list.contains(&f));
        assert!(res.filtered_list.len() <= 4);

        // Explicitly check Hasse derivative vanishing on an interpolated Q(x, y)
        let params = gs_params(32, 3, 2);
        let mons = monomial_list(params.weighted_deg, 2);
        let mut ops = 0u64;
        let mut mat = Vec::new();
        for &(x0, y0) in &pts {
            let mut xp = vec![1u64; params.weighted_deg + 1];
            for i in 1..=params.weighted_deg {
                xp[i] = mul_mod(xp[i - 1], x0, p);
            }
            let mut yp = vec![1u64; params.max_y_deg + 1];
            for j in 1..=params.max_y_deg {
                yp[j] = mul_mod(yp[j - 1], y0, p);
            }
            for &(a, b) in &[(0usize, 0usize), (1, 0), (0, 1)] {
                let mut row = vec![0u64; mons.len()];
                for (col, &(i, j)) in mons.iter().enumerate() {
                    if i >= a && j >= b {
                        let ca = if a == 0 { 1 } else { i as u64 };
                        let cb = if b == 0 { 1 } else { j as u64 };
                        row[col] = mul_mod(mul_mod(ca, cb, p), mul_mod(xp[i - a], yp[j - b], p), p);
                    }
                }
                mat.push(row);
            }
        }
        let (_, ns) = field::rref_nullspace(&mat, mons.len(), p, &mut ops);
        let q = BivPoly::from_monomial_vec(&mons, &ns[0]);
        for &(x0, y0) in &pts {
            assert_eq!(q.eval_hasse(x0, y0, 0, 0, p), 0);
            assert_eq!(q.eval_hasse(x0, y0, 1, 0, p), 0);
            assert_eq!(q.eval_hasse(x0, y0, 0, 1, p), 0);
        }
        assert!(q.vanishes_on_poly(&f, p, &mut ops));
    }

    #[test]
    fn test_ec_ag_rank_and_rho() {
        let mut rng = SplitMix64::new(9999);
        let mut used = Vec::new();
        let curve = generate_prime_order_curve(12, &mut rng, &mut used);
        assert!(curve.is_on_curve(curve.generator));
        assert_eq!(curve.mul_scalar(curve.order, curve.generator), Point::Infinity);

        let k = 1 + rng.gen_range(curve.order - 1);
        let q = curve.mul_scalar(k, curve.generator);
        let rho = pollard_rho_w16_neg(&curve, q, 77777, 100_000);
        assert!(rho.verified);
        assert_eq!(rho.recovered_k, Some(k));

        let p1 = curve.mul_scalar(7, curve.generator);
        let p2 = curve.mul_scalar(19, curve.generator);
        let q2 = curve.add(p1, p2);
        let (r3, r4) = check_ag_w_split_rank(&curve, &[p1, p2], q2, 2);
        assert_eq!(r3, 2);
        assert_eq!(r4, 3);
    }

    #[test]
    fn test_lagrange_interpolation_exact() {
        let p = 257u64;
        let pts = vec![(1, 5), (2, 13), (3, 25), (4, 41)]; // f(x) = 2x^2 + 2x + 1
        let (coeffs, deg) = lagrange_interpolate_fp(&pts, p);
        assert_eq!(deg, 2);
        assert_eq!(coeffs, vec![1, 2, 2]);
    }
}
