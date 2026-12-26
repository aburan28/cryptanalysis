#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

use padic_valuation_jet_ramification::{
    add_mod_u64, build_anomalous_control_curves, centered_newton_polygon_vertices,
    certify_ordinary_prime_order_curve, distinct_degree_factor_profile,
    division_numerator_denominator, inv_mod_u64, mul_mod_u64, poly_scale_mod, poly_sub_mod,
    pow_u128_exact, sample_ordinary_curves, solve_anomalous_1query, solve_bsgs_plain,
    solve_cyclefree_pollard_rho, solve_padic_torsion_valuation_search, sub_mod_u128, taylor_shift_mod,
    trunc_vp_u128, FpCurve, FpPoint, OpCounter, SplitMix64, ZModPrCurve,
};

// Frozen domain seeds from `SEEDS.json` (`0x0436000401601223`).
const SEED_A_P1: u64 = 0x1111_0436_2026_1223;
const SEED_AP_P1: u64 = 0x2222_0436_2026_1223;
const SEED_A_P2: u64 = 0x3333_0004_2026_1223;
const SEED_AP_P2: u64 = 0x4444_0004_2026_1223;
const SEED_A_P3: u64 = 0x5555_0160_2026_1223;
const SEED_AP_P3: u64 = 0x6666_0160_2026_1223;
const SEED_A_E2E: u64 = 0x7777_E2EE_2026_1223;
const SEED_AP_E2E: u64 = 0x8888_E2EE_2026_1223;

#[derive(Clone, Debug)]
struct Panel1PrecRow {
    r: u32,
    cells_tested: usize,
    torsion_lift_failures: usize,
    kernel_perturb_failures: usize,
    blind_probes: usize,
    hit_probes: usize,
    intermediate_valuations: usize,
    nonhit_positive_valuations: usize,
    hit_exact_r_count: usize,
    ggm_simulator_mismatches: usize,
}

#[derive(Clone, Debug)]
struct Panel1Summary {
    total_ordinary_curves: usize,
    total_cells: usize,
    torsion_lift_failures: usize,
    kernel_perturb_failures: usize,
    total_probes: usize,
    total_nonhit_probes: usize,
    total_hit_probes: usize,
    intermediate_valuations: usize,
    ggm_simulator_mismatches: usize,
    d2_samples_total: usize,
    d2_parity_matches: usize,
    d2_parity_z_abs: f64,
    d2_mi_bits: f64,
    anomalous_controls_total: usize,
    anomalous_1query_recoveries: usize,
    prec_rows: Vec<Panel1PrecRow>,
    stream_a_probes: usize,
    stream_ap_probes: usize,
}

#[derive(Clone, Debug)]
struct Panel2OrderRow {
    h: u32,
    cells_tested: usize,
    raw_lift_sensitive_cells: usize,
    raw_additivity_failed_cells: usize,
    raw_failed_triples: usize,
    total_triples: usize,
    lift_invariant_nonzero_cells: usize,
    lift_invariant_nonzero_triples: usize,
    dual_control_tested: usize,
    dual_control_recoveries: usize,
}

#[derive(Clone, Debug)]
struct Panel2Summary {
    total_ordinary_curves: usize,
    total_cells: usize,
    total_triples: usize,
    raw_lift_sensitive_cells: usize,
    raw_additivity_failed_cells: usize,
    lift_invariant_nonzero_cells: usize,
    lift_invariant_nonzero_triples: usize,
    anomalous_point_lift_invariant_checks: usize,
    anomalous_point_lift_mismatches: usize,
    anomalous_additive_triples: usize,
    anomalous_additive_failures: usize,
    dual_controls_total: usize,
    dual_control_recoveries: usize,
    order_rows: Vec<Panel2OrderRow>,
    stream_a_cells: usize,
    stream_ap_cells: usize,
}

#[derive(Clone, Debug)]
struct E2eRungRow {
    bits: u32,
    p: u64,
    n_order: u64,
    targets: usize,
    verified_padic: usize,
    verified_bsgs: usize,
    verified_rho: usize,
    median_ops30_padic: u64,
    median_ops30_bsgs: u64,
    median_ops30_rho: u64,
    median_ms_padic: f64,
    median_ms_bsgs: f64,
    median_ms_rho: f64,
    stream_a_median_ops30_padic: u64,
    stream_ap_median_ops30_padic: u64,
    stream_a_median_ops30_bsgs: u64,
    stream_ap_median_ops30_bsgs: u64,
    stream_a_median_ops30_rho: u64,
    stream_ap_median_ops30_rho: u64,
}

#[derive(Clone, Debug)]
struct Panel3Summary {
    small_p_curves: usize,
    small_p_generators_tested: usize,
    small_p_newton_polygon_mismatches: usize,
    small_p_radical_ddf_mismatches: usize,
    ell_curves: usize,
    ell_fibers_tested: usize,
    ell_ddf_mismatches: usize,
    functorial_fiber_mi_bits: f64,
    lubin_tate_controls_total: usize,
    lubin_tate_recoveries: usize,
    lubin_tate_mi_bits: f64,
    e2e_total_solves: usize,
    e2e_verified_solves: usize,
    padic_ops_exponent: f64,
    bsgs_ops_exponent: f64,
    rho_ops_exponent: f64,
    e2e_rows: Vec<E2eRungRow>,
}

fn read_peak_rss_kb() -> u64 {
    if let Ok(txt) = fs::read_to_string("/proc/self/status") {
        for line in txt.lines() {
            if let Some(rest) = line.strip_prefix("VmHWM:") {
                let num_str = rest.split_whitespace().next().unwrap_or("0");
                if let Ok(v) = num_str.parse::<u64>() {
                    return v;
                }
            }
        }
    }
    0
}

fn median_u64(vals: &[u64]) -> u64 {
    let mut s = vals.to_vec();
    s.sort_unstable();
    let mid = s.len() / 2;
    if !s.len().is_multiple_of(2) {
        s[mid]
    } else {
        (s[mid - 1] + s[mid]) / 2
    }
}

fn median_f64(vals: &[f64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let mid = s.len() / 2;
    if !s.len().is_multiple_of(2) {
        s[mid]
    } else {
        0.5 * (s[mid - 1] + s[mid])
    }
}

fn ols_log_log_slope(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let lx: Vec<f64> = xs.iter().map(|v| v.ln()).collect();
    let ly: Vec<f64> = ys.iter().map(|v| v.ln()).collect();
    let mx = lx.iter().sum::<f64>() / n;
    let my = ly.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in lx.iter().zip(ly.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

fn binary_mi_bits(n00: usize, n01: usize, n10: usize, n11: usize) -> f64 {
    let tot = (n00 + n01 + n10 + n11) as f64;
    if tot == 0.0 {
        return 0.0;
    }
    let px0 = (n00 + n01) as f64 / tot;
    let px1 = (n10 + n11) as f64 / tot;
    let py0 = (n00 + n10) as f64 / tot;
    let py1 = (n01 + n11) as f64 / tot;
    let mut mi = 0.0;
    for &(cnt, px, py) in &[
        (n00, px0, py0),
        (n01, px0, py1),
        (n10, px1, py0),
        (n11, px1, py1),
    ] {
        if cnt > 0 && px > 0.0 && py > 0.0 {
            let pxy = cnt as f64 / tot;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    mi.max(0.0)
}

fn run_panel1(anoms: &[(u32, FpCurve, FpPoint)]) -> Panel1Summary {
    let rungs = [10u32, 12, 14, 16, 18, 20];
    let precs = [1u32, 2, 3, 4, 6];
    let mut rng_a = SplitMix64::new(SEED_A_P1);
    let mut rng_ap = SplitMix64::new(SEED_AP_P1);

    let mut curves_a = Vec::with_capacity(72);
    let mut curves_ap = Vec::with_capacity(72);
    for &b in &rungs {
        curves_a.extend(sample_ordinary_curves(b, 12, &mut rng_a));
        curves_ap.extend(sample_ordinary_curves(b, 12, &mut rng_ap));
    }

    let mut prec_rows: Vec<Panel1PrecRow> = precs
        .iter()
        .map(|&r| Panel1PrecRow {
            r,
            cells_tested: 0,
            torsion_lift_failures: 0,
            kernel_perturb_failures: 0,
            blind_probes: 0,
            hit_probes: 0,
            intermediate_valuations: 0,
            nonhit_positive_valuations: 0,
            hit_exact_r_count: 0,
            ggm_simulator_mismatches: 0,
        })
        .collect();

    let mut d2_n00 = 0usize;
    let mut d2_n01 = 0usize;
    let mut d2_n10 = 0usize;
    let mut d2_n11 = 0usize;
    let mut stream_a_probes = 0usize;
    let mut stream_ap_probes = 0usize;
    let mut ops = OpCounter::default();

    for (stream_idx, (corpus, rng)) in [
        (&curves_a, &mut rng_a),
        (&curves_ap, &mut rng_ap),
    ]
    .into_iter()
    .enumerate()
    {
        for &(ref curve, p_gen) in corpus {
            let n = curve.order;
            let x_secret = rng.range_u64(2, n - 1);
            let q_target = curve.smul(x_secret, p_gen, &mut ops);
            let FpPoint::Affine { x: q_fp_x, .. } = q_target else {
                unreachable!()
            };

            // Pre-sample 64 non-hit blind probe scalars j != +- x_secret mod N.
            let mut blind_js = Vec::with_capacity(64);
            for _ in 0..512 {
                if blind_js.len() >= 64 {
                    break;
                }
                let j = rng.range_u64(1, n);
                if j != x_secret && j != (n - x_secret) {
                    blind_js.push(j);
                }
            }
            assert_eq!(blind_js.len(), 64);

            // Precompute F_p [j]P abscissae for single-Fp-abscissa / GGM simulator check.
            let blind_fp_x: Vec<u64> = blind_js
                .iter()
                .map(|&j| match curve.smul(j, p_gen, &mut ops) {
                    FpPoint::Affine { x, .. } => x,
                    FpPoint::Infinity => u64::MAX,
                })
                .collect();

            for row in &mut prec_rows {
                let r = row.r;
                let lifted = ZModPrCurve::new(curve.p, r, curve.a as u128, curve.b as u128);
                let p_hat = lifted.canonical_prime_to_p_torsion_lift(p_gen, n, 0, &mut ops);
                let q_hat = lifted.canonical_prime_to_p_torsion_lift(q_target, n, 0, &mut ops);
                let p_hat_pert = lifted.canonical_prime_to_p_torsion_lift(p_gen, n, 17, &mut ops);

                row.cells_tested += 1;
                if !lifted.eq_projective(p_hat, p_hat_pert) {
                    row.kernel_perturb_failures += 1;
                }

                let np = lifted.smul(n as u128, p_hat, &mut ops);
                let nq = lifted.smul(n as u128, q_hat, &mut ops);
                let xp = lifted.smul(x_secret as u128, p_hat, &mut ops);
                if !lifted.is_infinity(np)
                    || !lifted.is_infinity(nq)
                    || !lifted.eq_projective(q_hat, xp)
                {
                    row.torsion_lift_failures += 1;
                }

                let x_qhat = lifted.affine_x(q_hat, &mut ops).expect("Q_hat affine");

                // 64 blind non-hit probes
                for (&j, &j_fp_x) in blind_js.iter().zip(blind_fp_x.iter()) {
                    let jp_hat = lifted.smul(j as u128, p_hat, &mut ops);
                    let x_jhat = lifted.affine_x(jp_hat, &mut ops).expect("[j]P_hat affine");
                    let diff = sub_mod_u128(x_qhat, x_jhat, lifted.modulus);
                    let inv_jr = trunc_vp_u128(diff, curve.p, r);
                    let ggm_sim = if q_fp_x == j_fp_x { r } else { 0 };
                    row.blind_probes += 1;
                    if (1..r).contains(&inv_jr) {
                        row.intermediate_valuations += 1;
                    }
                    if inv_jr > 0 {
                        row.nonhit_positive_valuations += 1;
                    }
                    if inv_jr != ggm_sim {
                        row.ggm_simulator_mismatches += 1;
                    }
                    if stream_idx == 0 {
                        stream_a_probes += 1;
                    } else {
                        stream_ap_probes += 1;
                    }
                }

                // 2 exact fiber-endpoint probes j = x_secret and j = N - x_secret
                for &j_hit in &[x_secret, n - x_secret] {
                    let jp_hat = lifted.smul(j_hit as u128, p_hat, &mut ops);
                    let x_jhat = lifted.affine_x(jp_hat, &mut ops).expect("hit affine");
                    let diff = sub_mod_u128(x_qhat, x_jhat, lifted.modulus);
                    let inv_jr = trunc_vp_u128(diff, curve.p, r);
                    let ggm_sim = r; // Q == +-[j_hit] P
                    row.hit_probes += 1;
                    if inv_jr == r {
                        row.hit_exact_r_count += 1;
                    }
                    if (1..r).contains(&inv_jr) {
                        row.intermediate_valuations += 1;
                    }
                    if inv_jr != ggm_sim {
                        row.ggm_simulator_mismatches += 1;
                    }
                    if stream_idx == 0 {
                        stream_a_probes += 1;
                    } else {
                        stream_ap_probes += 1;
                    }
                }

                // Secondary hedge D2 at r = 4: first higher p-adic digit d_1(k) of x([k] P_hat)
                if r == 4 {
                    let sample_cap = (n - 1).min(128);
                    let mut cur = p_hat;
                    for k in 1..=sample_cap {
                        let xk = lifted.affine_x(cur, &mut ops).expect("[k]P_hat affine");
                        let d1 = ((xk / (curve.p as u128)) % (curve.p as u128)) as u64;
                        let bk = (k & 1) as usize;
                        let bd = (d1 & 1) as usize;
                        match (bk, bd) {
                            (0, 0) => d2_n00 += 1,
                            (0, 1) => d2_n01 += 1,
                            (1, 0) => d2_n10 += 1,
                            _ => d2_n11 += 1,
                        }
                        if k < sample_cap {
                            cur = lifted.add(cur, p_hat, &mut ops);
                        }
                    }
                }
            }
        }
    }

    // Anomalous #E(F_p) = p 1-query calibration control (24 curves)
    let mut anom_rng = SplitMix64::new(SEED_A_P1 ^ 0xA404_A404);
    let mut anom_ok = 0usize;
    for &(_bits, ref acurve, agen) in anoms {
        let x_true = anom_rng.range_u64(2, acurve.p - 1);
        let q = acurve.smul(x_true, agen, &mut ops);
        if solve_anomalous_1query(acurve, agen, q) == Some(x_true) {
            anom_ok += 1;
        }
    }

    let d2_tot = d2_n00 + d2_n01 + d2_n10 + d2_n11;
    let d2_matches = d2_n00 + d2_n11;
    let expected = 0.5 * (d2_tot as f64);
    let sigma = (0.25 * (d2_tot as f64)).sqrt();
    let d2_z_abs = ((d2_matches as f64) - expected).abs() / sigma;
    let d2_mi = binary_mi_bits(d2_n00, d2_n01, d2_n10, d2_n11);

    let total_cells = prec_rows.iter().map(|r| r.cells_tested).sum();
    let torsion_lift_failures = prec_rows.iter().map(|r| r.torsion_lift_failures).sum();
    let kernel_perturb_failures = prec_rows.iter().map(|r| r.kernel_perturb_failures).sum();
    let total_nonhit_probes: usize = prec_rows.iter().map(|r| r.blind_probes).sum();
    let total_hit_probes: usize = prec_rows.iter().map(|r| r.hit_probes).sum();
    let intermediate_valuations = prec_rows.iter().map(|r| r.intermediate_valuations).sum();
    let ggm_simulator_mismatches = prec_rows.iter().map(|r| r.ggm_simulator_mismatches).sum();

    Panel1Summary {
        total_ordinary_curves: curves_a.len() + curves_ap.len(),
        total_cells,
        torsion_lift_failures,
        kernel_perturb_failures,
        total_probes: total_nonhit_probes + total_hit_probes,
        total_nonhit_probes,
        total_hit_probes,
        intermediate_valuations,
        ggm_simulator_mismatches,
        d2_samples_total: d2_tot,
        d2_parity_matches: d2_matches,
        d2_parity_z_abs: d2_z_abs,
        d2_mi_bits: d2_mi,
        anomalous_controls_total: anoms.len(),
        anomalous_1query_recoveries: anom_ok,
        prec_rows,
        stream_a_probes,
        stream_ap_probes,
    }
}

/// Synthetic additive `N`-torsion dual-number jet group `(Z / N Z)[T] / (T^{h+1})` positive control:
/// multiply `P = 1 + c_1 T + ... + c_h T^h` by `x` via repeated polynomial multiplication or
/// additive scalar action `[x](r_0, j_1, ..., j_h) = (x * r_0 mod N, x * j_1 mod N, ...)`.
fn run_synthetic_dual_number_control(n_order: u64, h: u32, rng: &mut SplitMix64) -> bool {
    let len = (h as usize) + 1;
    let mut p_jet = vec![0u64; len];
    p_jet[0] = 1;
    p_jet[1] = rng.range_u64(1, n_order); // non-zero first N-primary jet coordinate
    for slot in p_jet.iter_mut().skip(2) {
        *slot = rng.range_u64(0, n_order);
    }
    let x_true = rng.range_u64(2, n_order - 1);
    let q_jet: Vec<u64> = p_jet
        .iter()
        .map(|&c| mul_mod_u64(x_true, c, n_order))
        .collect();

    // Check exact additivity on a random triple (u, v, u + v)
    let u = rng.range_u64(1, n_order);
    let v = rng.range_u64(1, n_order);
    let uv = add_mod_u64(u, v, n_order);
    for &coeff in p_jet.iter().take(len).skip(1) {
        let ju = mul_mod_u64(u, coeff, n_order);
        let jv = mul_mod_u64(v, coeff, n_order);
        let juv = mul_mod_u64(uv, coeff, n_order);
        if add_mod_u64(ju, jv, n_order) != juv {
            return false;
        }
    }
    let inv_j1_p = inv_mod_u64(p_jet[1], n_order).expect("c_1 invertible mod N");
    let x_rec = mul_mod_u64(q_jet[1], inv_j1_p, n_order);
    x_rec == x_true
}

fn run_panel2(anoms: &[(u32, FpCurve, FpPoint)]) -> Panel2Summary {
    let rungs = [10u32, 12, 14, 16, 18];
    let orders_h = [1u32, 2, 3, 4];
    let mut rng_a = SplitMix64::new(SEED_A_P2);
    let mut rng_ap = SplitMix64::new(SEED_AP_P2);

    let mut curves_a = Vec::with_capacity(80);
    let mut curves_ap = Vec::with_capacity(80);
    for &b in &rungs {
        curves_a.extend(sample_ordinary_curves(b, 16, &mut rng_a));
        curves_ap.extend(sample_ordinary_curves(b, 16, &mut rng_ap));
    }

    let mut order_rows: Vec<Panel2OrderRow> = orders_h
        .iter()
        .map(|&h| Panel2OrderRow {
            h,
            cells_tested: 0,
            raw_lift_sensitive_cells: 0,
            raw_additivity_failed_cells: 0,
            raw_failed_triples: 0,
            total_triples: 0,
            lift_invariant_nonzero_cells: 0,
            lift_invariant_nonzero_triples: 0,
            dual_control_tested: 0,
            dual_control_recoveries: 0,
        })
        .collect();

    let mut stream_a_cells = 0usize;
    let mut stream_ap_cells = 0usize;
    let mut ops = OpCounter::default();

    for (stream_idx, (corpus, rng)) in [
        (&curves_a, &mut rng_a),
        (&curves_ap, &mut rng_ap),
    ]
    .into_iter()
    .enumerate()
    {
        for &(ref curve, p_gen) in corpus {
            let p = curve.p;
            let n = curve.order;

            // Pre-sample 10 random subgroup triples (k1, k2, k1 + k2 mod N) with non-infinity points.
            let mut triples = Vec::with_capacity(10);
            for _ in 0..128 {
                if triples.len() >= 10 {
                    break;
                }
                let k1 = rng.range_u64(1, n - 1);
                let k2 = rng.range_u64(1, n - 1);
                let k12 = add_mod_u64(k1, k2, n);
                if k12 == 0 {
                    continue;
                }
                let r1 = curve.smul(k1, p_gen, &mut ops);
                let r2 = curve.smul(k2, p_gen, &mut ops);
                let r12 = curve.add(r1, r2, &mut ops);
                triples.push((r1, r2, r12));
            }
            assert_eq!(triples.len(), 10);

            for (row_idx, row) in order_rows.iter_mut().enumerate() {
                let h = row.h;
                let r_prec = h + 1; // Z / p^{h+1} Z
                let ph = pow_u128_exact(p, h);
                row.cells_tested += 1;
                if stream_idx == 0 {
                    stream_a_cells += 1;
                } else {
                    stream_ap_cells += 1;
                }

                // 4 admissible curve + point lift perturbations `(u, v, delta_x)`
                let pert_specs: [(u128, u128, u128); 4] = [
                    (0, 0, 0),
                    (1, 0, 0),
                    (0, 1, 1),
                    (2 % (p as u128), 3 % (p as u128), 5 % (p as u128)),
                ];
                let FpPoint::Affine { x: gx, y: gy } = p_gen else {
                    unreachable!()
                };
                let mut raw_jets = [0u128; 4];
                for (p_idx, &(u, v, dx)) in pert_specs.iter().enumerate() {
                    let a_l = (curve.a as u128) + u * (p as u128);
                    let b_l = (curve.b as u128) + v * (p as u128);
                    let lifted = ZModPrCurve::new(p, r_prec, a_l, b_l);
                    let t_p = lifted.hensel_point_lift(gx, gy, dx, &mut ops);
                    let n_tp = lifted.smul(n as u128, t_p, &mut ops);
                    raw_jets[p_idx] = lifted.formal_kernel_jet(n_tp, &mut ops) % ph;
                }
                if raw_jets.iter().any(|&v| v != raw_jets[0]) {
                    row.raw_lift_sensitive_cells += 1;
                }

                // Evaluate raw unquotiented jet vs cocycle-quotiented lift-invariant jet across 10 triples
                let base_lifted = ZModPrCurve::new(p, r_prec, curve.a as u128, curve.b as u128);
                let mut cell_raw_add_fail = false;
                let mut cell_inv_nonzero = false;

                for &(r1, r2, r12) in &triples {
                    let (FpPoint::Affine { x: x1, y: y1 }, FpPoint::Affine { x: x2, y: y2 }, FpPoint::Affine { x: x12, y: y12 }) =
                        (r1, r2, r12)
                    else {
                        unreachable!()
                    };
                    // Raw unquotiented section `delta_x = 0`
                    let t1 = base_lifted.hensel_point_lift(x1, y1, 0, &mut ops);
                    let t2 = base_lifted.hensel_point_lift(x2, y2, 0, &mut ops);
                    let t12 = base_lifted.hensel_point_lift(x12, y12, 0, &mut ops);

                    let j1_raw =
                        base_lifted.formal_kernel_jet(base_lifted.smul(n as u128, t1, &mut ops), &mut ops) % ph;
                    let j2_raw =
                        base_lifted.formal_kernel_jet(base_lifted.smul(n as u128, t2, &mut ops), &mut ops) % ph;
                    let j12_raw =
                        base_lifted.formal_kernel_jet(base_lifted.smul(n as u128, t12, &mut ops), &mut ops) % ph;

                    row.total_triples += 1;
                    if (j1_raw + j2_raw) % ph != j12_raw {
                        row.raw_failed_triples += 1;
                        cell_raw_add_fail = true;
                    }

                    // Cocycle-quotiented lift-invariant point lifts (`[N]^{-1} mod p^h` projection)
                    let s1_hat = base_lifted.canonical_prime_to_p_torsion_lift(r1, n, 3, &mut ops);
                    let s2_hat = base_lifted.canonical_prime_to_p_torsion_lift(r2, n, 7, &mut ops);
                    let s12_hat = base_lifted.canonical_prime_to_p_torsion_lift(r12, n, 11, &mut ops);

                    let j1_inv =
                        base_lifted.formal_kernel_jet(base_lifted.smul(n as u128, s1_hat, &mut ops), &mut ops) % ph;
                    let j2_inv =
                        base_lifted.formal_kernel_jet(base_lifted.smul(n as u128, s2_hat, &mut ops), &mut ops) % ph;
                    let j12_inv =
                        base_lifted.formal_kernel_jet(base_lifted.smul(n as u128, s12_hat, &mut ops), &mut ops) % ph;

                    if j1_inv != 0 || j2_inv != 0 || j12_inv != 0 {
                        row.lift_invariant_nonzero_triples += 1;
                        cell_inv_nonzero = true;
                    }
                }
                if cell_raw_add_fail {
                    row.raw_additivity_failed_cells += 1;
                }
                if cell_inv_nonzero {
                    row.lift_invariant_nonzero_cells += 1;
                }

                // Synthetic dual-number N-jet control (160 total = 40 per h across first 40 curves/h)
                if row.dual_control_tested < 40 && (row_idx < 4) {
                    row.dual_control_tested += 1;
                    if run_synthetic_dual_number_control(n, h, rng) {
                        row.dual_control_recoveries += 1;
                    }
                }
            }
        }
    }

    // Anomalous #E(F_p) = p point-lift invariance & additivity calibration (24 curves * 10 triples)
    let mut anom_lift_checks = 0usize;
    let mut anom_lift_mismatches = 0usize;
    let mut anom_triples = 0usize;
    let mut anom_triple_fails = 0usize;
    let mut arng = SplitMix64::new(SEED_A_P2 ^ 0xA004_A004);
    for &(_bits, ref ac, ag) in anoms {
        let p = ac.p;
        // Find non-canonical curve lift `(a + u*p, b)` with nonzero J_1(P)
        let mut chosen = ZModPrCurve::new(p, 2, ac.a as u128, ac.b as u128);
        let FpPoint::Affine { x: gx, y: gy } = ag else {
            unreachable!()
        };
        for u in 0..8u128 {
            let cand = ZModPrCurve::new(p, 2, (ac.a as u128) + u * (p as u128), ac.b as u128);
            let tp = cand.hensel_point_lift(gx, gy, 0, &mut ops);
            let jp = cand.formal_kernel_jet(cand.smul(p as u128, tp, &mut ops), &mut ops) % (p as u128);
            if jp != 0 {
                chosen = cand;
                break;
            }
        }
        // Check point-lift invariance across delta_x in {0, 1, 5, 13}
        let base_tp = chosen.hensel_point_lift(gx, gy, 0, &mut ops);
        let j0 = chosen.formal_kernel_jet(chosen.smul(p as u128, base_tp, &mut ops), &mut ops) % (p as u128);
        for &dx in &[1u128, 5, 13] {
            anom_lift_checks += 1;
            let tp_dx = chosen.hensel_point_lift(gx, gy, dx, &mut ops);
            let j_dx =
                chosen.formal_kernel_jet(chosen.smul(p as u128, tp_dx, &mut ops), &mut ops) % (p as u128);
            if j_dx != j0 {
                anom_lift_mismatches += 1;
            }
        }
        for _ in 0..10 {
            let k1 = arng.range_u64(1, p - 1);
            let k2 = arng.range_u64(1, p - 1);
            let k12 = add_mod_u64(k1, k2, p);
            if k12 == 0 {
                continue;
            }
            let (FpPoint::Affine { x: x1, y: y1 }, FpPoint::Affine { x: x2, y: y2 }, FpPoint::Affine { x: x12, y: y12 }) =
                (
                    ac.smul(k1, ag, &mut ops),
                    ac.smul(k2, ag, &mut ops),
                    ac.smul(k12, ag, &mut ops),
                )
            else {
                unreachable!()
            };
            let j1 = chosen.formal_kernel_jet(
                chosen.smul(p as u128, chosen.hensel_point_lift(x1, y1, 2, &mut ops), &mut ops),
                &mut ops,
            ) % (p as u128);
            let j2 = chosen.formal_kernel_jet(
                chosen.smul(p as u128, chosen.hensel_point_lift(x2, y2, 7, &mut ops), &mut ops),
                &mut ops,
            ) % (p as u128);
            let j12 = chosen.formal_kernel_jet(
                chosen.smul(p as u128, chosen.hensel_point_lift(x12, y12, 11, &mut ops), &mut ops),
                &mut ops,
            ) % (p as u128);
            anom_triples += 1;
            if (j1 + j2) % (p as u128) != j12 {
                anom_triple_fails += 1;
            }
        }
    }

    Panel2Summary {
        total_ordinary_curves: curves_a.len() + curves_ap.len(),
        total_cells: order_rows.iter().map(|r| r.cells_tested).sum(),
        total_triples: order_rows.iter().map(|r| r.total_triples).sum(),
        raw_lift_sensitive_cells: order_rows.iter().map(|r| r.raw_lift_sensitive_cells).sum(),
        raw_additivity_failed_cells: order_rows
            .iter()
            .map(|r| r.raw_additivity_failed_cells)
            .sum(),
        lift_invariant_nonzero_cells: order_rows
            .iter()
            .map(|r| r.lift_invariant_nonzero_cells)
            .sum(),
        lift_invariant_nonzero_triples: order_rows
            .iter()
            .map(|r| r.lift_invariant_nonzero_triples)
            .sum(),
        anomalous_point_lift_invariant_checks: anom_lift_checks,
        anomalous_point_lift_mismatches: anom_lift_mismatches,
        anomalous_additive_triples: anom_triples,
        anomalous_additive_failures: anom_triple_fails,
        dual_controls_total: order_rows.iter().map(|r| r.dual_control_tested).sum(),
        dual_control_recoveries: order_rows.iter().map(|r| r.dual_control_recoveries).sum(),
        order_rows,
        stream_a_cells,
        stream_ap_cells,
    }
}

fn run_panel3() -> Panel3Summary {
    let mut ops = OpCounter::default();
    let mut rng_a = SplitMix64::new(SEED_A_P3);
    let mut rng_ap = SplitMix64::new(SEED_AP_P3);

    // 1. Small-prime [p]-division Newton polygon & F_p radical DDF audit (16 curves, p in {11..37})
    let small_ps = [11u64, 13, 17, 19, 23, 29, 31, 37];
    let mut small_p_curves = 0usize;
    let mut small_p_gens = 0usize;
    let mut small_p_np_mismatches = 0usize;
    let mut small_p_ddf_mismatches = 0usize;

    for &p in &small_ps {
        let mut found = Vec::new();
        for a in 1..p {
            for b in 1..p {
                if let Some((c, g)) = certify_ordinary_prime_order_curve(p, a, b) {
                    found.push((c, g));
                    if found.len() >= 2 {
                        break;
                    }
                }
            }
            if found.len() >= 2 {
                break;
            }
        }
        assert_eq!(found.len(), 2);
        for (curve, p_gen) in found {
            small_p_curves += 1;
            let n = curve.order;
            let lifted = ZModPrCurve::new(p, 3, curve.a as u128, curve.b as u128);
            let p_hat = lifted.canonical_prime_to_p_torsion_lift(p_gen, n, 0, &mut ops);
            let (phi_p, psi_p_sq) =
                division_numerator_denominator(p as usize, curve.a as u128, curve.b as u128, lifted.modulus);
            let p_inv_n = inv_mod_u64(p % n, n).expect("gcd(p, N) = 1");
            let expected_hull = vec![(1usize, 1u32), (p as usize, 0u32), ((p * p) as usize, 0u32)];

            let mut base_ddf: Option<(Vec<(usize, usize)>, u64)> = None;
            for x_sc in 1..n {
                small_p_gens += 1;
                let q_hat = lifted.smul(x_sc as u128, p_hat, &mut ops);
                let xq = lifted.affine_x(q_hat, &mut ops).unwrap();
                let tq = lifted.smul(p_inv_n as u128, q_hat, &mut ops);
                let xt = lifted.affine_x(tq, &mut ops).unwrap();

                let phi_fiber = poly_sub_mod(
                    &phi_p,
                    &poly_scale_mod(xq, &psi_p_sq, lifted.modulus),
                    lifted.modulus,
                );
                let shifted = taylor_shift_mod(&phi_fiber, xt, lifted.modulus);
                let hull = centered_newton_polygon_vertices(&shifted, p, 3);
                if hull != expected_hull || shifted[0] != 0 {
                    small_p_np_mismatches += 1;
                }

                // Separable radical G_Q(Z) where Phi_{p, Q}(X) == G_Q(X^p) mod p
                let mut g_rad = vec![0u64; (p as usize) + 1];
                for (j, slot) in g_rad.iter_mut().enumerate().take((p as usize) + 1) {
                    let idx = j * (p as usize);
                    *slot = (phi_fiber.get(idx).copied().unwrap_or(0) % (p as u128)) as u64;
                }
                let ddf = distinct_degree_factor_profile(&g_rad, p);
                if let Some(ref b_ddf) = base_ddf {
                    if &ddf != b_ddf {
                        small_p_ddf_mismatches += 1;
                    }
                } else {
                    base_ddf = Some(ddf);
                }
            }
        }
    }

    // 2. 12b..20b [ell]-division fiber extension-degree invariance (40 curves * 16 generators * 4 primes)
    //    vs planted Lubin-Tate / (1 + p)^x mod p^3 p-primary positive control (640 trials)
    let ell_list = [2usize, 3, 5, 7];
    let mut ell_curves = 0usize;
    let mut ell_fibers = 0usize;
    let mut ell_mismatches = 0usize;
    let mut lt_total = 0usize;
    let mut lt_ok = 0usize;
    let mut lt_n00 = 0usize;
    let mut lt_n11 = 0usize;

    for &bits in &[12u32, 14, 16, 18, 20] {
        let mut batch = sample_ordinary_curves(bits, 4, &mut rng_a);
        batch.extend(sample_ordinary_curves(bits, 4, &mut rng_ap));
        for (curve, p_gen) in batch {
            ell_curves += 1;
            let p = curve.p;
            let n = curve.order;
            let FpPoint::Affine { x: px, .. } = p_gen else {
                unreachable!()
            };

            struct DivSpec {
                phi_l: Vec<u128>,
                psi_l_sq: Vec<u128>,
                base_ddf: (Vec<(usize, usize)>, u64),
            }
            let div_pairs: Vec<DivSpec> =
                ell_list
                    .iter()
                    .map(|&ell| {
                        let (phi_l, psi_l_sq) = division_numerator_denominator(
                            ell,
                            curve.a as u128,
                            curve.b as u128,
                            p as u128,
                        );
                        let base_poly_u128 = poly_sub_mod(
                            &phi_l,
                            &poly_scale_mod(px as u128, &psi_l_sq, p as u128),
                            p as u128,
                        );
                        let base_poly_u64: Vec<u64> =
                            base_poly_u128.iter().map(|&v| v as u64).collect();
                        let base_ddf = distinct_degree_factor_profile(&base_poly_u64, p);
                        DivSpec {
                            phi_l,
                            psi_l_sq,
                            base_ddf,
                        }
                    })
                    .collect();

            for _ in 0..16 {
                let x_sc = rng_a.range_u64(2, n - 1);
                let q_pt = curve.smul(x_sc, p_gen, &mut ops);
                let FpPoint::Affine { x: qx, .. } = q_pt else {
                    unreachable!()
                };
                for spec in &div_pairs {
                    ell_fibers += 1;
                    let q_poly_u128 = poly_sub_mod(
                        &spec.phi_l,
                        &poly_scale_mod(qx as u128, &spec.psi_l_sq, p as u128),
                        p as u128,
                    );
                    let q_poly_u64: Vec<u64> = q_poly_u128.iter().map(|&v| v as u64).collect();
                    let q_ddf = distinct_degree_factor_profile(&q_poly_u64, p);
                    if q_ddf != spec.base_ddf {
                        ell_mismatches += 1;
                    }
                }

                // Planted p-primary Lubin-Tate / 1+p-unit multiplicative filtration control:
                // In U_1 = 1 + p (Z / p^3 Z), g = 1 + p has order p^2; for x_lt in Z / p^2 Z,
                // g^{x_lt} = 1 + x_lt * p + C(x_lt, 2) * p^2 (mod p^3), so exact lower filtration
                // valuation jump v_p(g^{x_lt} - 1) = 1 + v_p(x_lt) and 2-step p-adic digit extraction
                // recover x_lt = d_0 + d_1 * p mod p^2 with 100% accuracy!
                lt_total += 1;
                let p2 = (p as u128) * (p as u128);
                let p3 = p2 * (p as u128);
                let x_lt = (rng_ap.next_u64() as u128) % p2;
                // Compute (1 + p)^{x_lt} mod p^3 via binary exponentiation
                let mut acc = 1u128;
                let mut base = 1u128 + (p as u128);
                let mut e = x_lt;
                for _ in 0..64 {
                    if e == 0 {
                        break;
                    }
                    if (e & 1) == 1 {
                        acc = padic_valuation_jet_ramification::mul_mod_u128(acc, base, p3);
                    }
                    base = padic_valuation_jet_ramification::mul_mod_u128(base, base, p3);
                    e >>= 1;
                }
                let d0 = ((acc - 1) / (p as u128)) % (p as u128);
                // Divide out (1 + p)^{d0} mod p^3 to extract d1
                let mut g_d0 = 1u128;
                let mut b2 = 1u128 + (p as u128);
                let mut e0 = d0;
                for _ in 0..32 {
                    if e0 == 0 {
                        break;
                    }
                    if (e0 & 1) == 1 {
                        g_d0 = padic_valuation_jet_ramification::mul_mod_u128(g_d0, b2, p3);
                    }
                    b2 = padic_valuation_jet_ramification::mul_mod_u128(b2, b2, p3);
                    e0 >>= 1;
                }
                let inv_gd0 =
                    padic_valuation_jet_ramification::inv_mod_u128(g_d0, p3).expect("unit mod p^3");
                let rem_u2 = padic_valuation_jet_ramification::mul_mod_u128(acc, inv_gd0, p3);
                let d1 = ((rem_u2 - 1) / p2) % (p as u128);
                let x_lt_rec = d0 + d1 * (p as u128);
                if x_lt_rec == x_lt {
                    lt_ok += 1;
                    if (d0 & 1) == 0 {
                        lt_n00 += 1;
                    } else {
                        lt_n11 += 1;
                    }
                }
            }
        }
    }
    let lt_mi_bits = binary_mi_bits(lt_n00, 0, 0, lt_n11);
    let functorial_mi_bits =
        if small_p_np_mismatches == 0 && small_p_ddf_mismatches == 0 && ell_mismatches == 0 {
            0.0
        } else {
            1.0
        };

    // 3. Cold 12b..20b End-to-End ECDLP Benchmark (5 sealed curves * 32 targets * 3 arms = 480 solves)
    struct SealedRung {
        bits: u32,
        p: u64,
        a: u64,
        b: u64,
        n_order: u64,
        gx: u64,
        gy: u64,
        dp_bits: u32,
    }
    let sealed: [SealedRung; 5] = [
        SealedRung { bits: 12, p: 4099, a: 1, b: 34, n_order: 4049, gx: 1, gy: 6, dp_bits: 3 },
        SealedRung { bits: 14, p: 16411, a: 1, b: 36, n_order: 16657, gx: 2, gy: 5113, dp_bits: 4 },
        SealedRung { bits: 16, p: 65521, a: 1, b: 35, n_order: 65761, gx: 2, gy: 36051, dp_bits: 4 },
        SealedRung { bits: 18, p: 262147, a: 1, b: 6, n_order: 262111, gx: 2, gy: 4, dp_bits: 5 },
        SealedRung { bits: 20, p: 1048583, a: 1, b: 104, n_order: 1048601, gx: 4, gy: 49280, dp_bits: 6 },
    ];

    let mut rng_e2e_a = SplitMix64::new(SEED_A_E2E);
    let mut rng_e2e_ap = SplitMix64::new(SEED_AP_E2E);
    let mut e2e_rows = Vec::with_capacity(5);
    let mut e2e_total = 0usize;
    let mut e2e_verified = 0usize;

    for sr in &sealed {
        let (bits, p, a, b, n_order, gx, gy, dp_bits) = (
            sr.bits, sr.p, sr.a, sr.b, sr.n_order, sr.gx, sr.gy, sr.dp_bits,
        );
        let curve = FpCurve {
            p,
            a,
            b,
            order: n_order,
        };
        let p_gen = FpPoint::Affine { x: gx, y: gy };
        assert!(curve.is_on_curve(p_gen));

        let mut ops_padic_a = Vec::with_capacity(16);
        let mut ops_padic_ap = Vec::with_capacity(16);
        let mut ops_bsgs_a = Vec::with_capacity(16);
        let mut ops_bsgs_ap = Vec::with_capacity(16);
        let mut ops_rho_a = Vec::with_capacity(16);
        let mut ops_rho_ap = Vec::with_capacity(16);

        let mut ms_padic = Vec::with_capacity(32);
        let mut ms_bsgs = Vec::with_capacity(32);
        let mut ms_rho = Vec::with_capacity(32);

        let mut v_padic = 0usize;
        let mut v_bsgs = 0usize;
        let mut v_rho = 0usize;

        for stream in 0..2usize {
            let srng = if stream == 0 {
                &mut rng_e2e_a
            } else {
                &mut rng_e2e_ap
            };
            for t_idx in 0..16usize {
                let x_true = srng.range_u64(2, n_order - 1);
                let q_target = curve.smul(x_true, p_gen, &mut ops);
                let rho_seed = srng.next_u64() ^ ((bits as u64) << 32) ^ (t_idx as u64);

                // Arm 1: padic_torsion_valuation_search
                let t0 = Instant::now();
                let (rec_p, cnt_p) = solve_padic_torsion_valuation_search(&curve, p_gen, q_target);
                let dt_p = t0.elapsed().as_secs_f64() * 1000.0;
                e2e_total += 1;
                if let Some(xp) = rec_p {
                    if xp == x_true && curve.smul(xp, p_gen, &mut ops) == q_target {
                        v_padic += 1;
                        e2e_verified += 1;
                    }
                }
                ms_padic.push(dt_p);
                if stream == 0 {
                    ops_padic_a.push(cnt_p.ops30());
                } else {
                    ops_padic_ap.push(cnt_p.ops30());
                }

                // Arm 2: bsgs_plain
                let t1 = Instant::now();
                let (rec_b, cnt_b) = solve_bsgs_plain(&curve, p_gen, q_target);
                let dt_b = t1.elapsed().as_secs_f64() * 1000.0;
                e2e_total += 1;
                if let Some(xb) = rec_b {
                    if xb == x_true && curve.smul(xb, p_gen, &mut ops) == q_target {
                        v_bsgs += 1;
                        e2e_verified += 1;
                    }
                }
                ms_bsgs.push(dt_b);
                if stream == 0 {
                    ops_bsgs_a.push(cnt_b.ops30());
                } else {
                    ops_bsgs_ap.push(cnt_b.ops30());
                }

                // Arm 3: cyclefree_pollard_rho (W = 16)
                let t2 = Instant::now();
                let (rec_r, cnt_r) =
                    solve_cyclefree_pollard_rho(&curve, p_gen, q_target, dp_bits, rho_seed);
                let dt_r = t2.elapsed().as_secs_f64() * 1000.0;
                e2e_total += 1;
                if let Some(xr) = rec_r {
                    if xr == x_true && curve.smul(xr, p_gen, &mut ops) == q_target {
                        v_rho += 1;
                        e2e_verified += 1;
                    }
                }
                ms_rho.push(dt_r);
                if stream == 0 {
                    ops_rho_a.push(cnt_r.ops30());
                } else {
                    ops_rho_ap.push(cnt_r.ops30());
                }
            }
        }

        let mut all_padic = ops_padic_a.clone();
        all_padic.extend_from_slice(&ops_padic_ap);
        let mut all_bsgs = ops_bsgs_a.clone();
        all_bsgs.extend_from_slice(&ops_bsgs_ap);
        let mut all_rho = ops_rho_a.clone();
        all_rho.extend_from_slice(&ops_rho_ap);

        e2e_rows.push(E2eRungRow {
            bits,
            p,
            n_order,
            targets: 32,
            verified_padic: v_padic,
            verified_bsgs: v_bsgs,
            verified_rho: v_rho,
            median_ops30_padic: median_u64(&all_padic),
            median_ops30_bsgs: median_u64(&all_bsgs),
            median_ops30_rho: median_u64(&all_rho),
            median_ms_padic: median_f64(&ms_padic),
            median_ms_bsgs: median_f64(&ms_bsgs),
            median_ms_rho: median_f64(&ms_rho),
            stream_a_median_ops30_padic: median_u64(&ops_padic_a),
            stream_ap_median_ops30_padic: median_u64(&ops_padic_ap),
            stream_a_median_ops30_bsgs: median_u64(&ops_bsgs_a),
            stream_ap_median_ops30_bsgs: median_u64(&ops_bsgs_ap),
            stream_a_median_ops30_rho: median_u64(&ops_rho_a),
            stream_ap_median_ops30_rho: median_u64(&ops_rho_ap),
        });
    }

    let ns_f64: Vec<f64> = e2e_rows.iter().map(|r| r.n_order as f64).collect();
    let padic_y: Vec<f64> = e2e_rows.iter().map(|r| r.median_ops30_padic as f64).collect();
    let bsgs_y: Vec<f64> = e2e_rows.iter().map(|r| r.median_ops30_bsgs as f64).collect();
    let rho_y: Vec<f64> = e2e_rows.iter().map(|r| r.median_ops30_rho as f64).collect();

    Panel3Summary {
        small_p_curves,
        small_p_generators_tested: small_p_gens,
        small_p_newton_polygon_mismatches: small_p_np_mismatches,
        small_p_radical_ddf_mismatches: small_p_ddf_mismatches,
        ell_curves,
        ell_fibers_tested: ell_fibers,
        ell_ddf_mismatches: ell_mismatches,
        functorial_fiber_mi_bits: functorial_mi_bits,
        lubin_tate_controls_total: lt_total,
        lubin_tate_recoveries: lt_ok,
        lubin_tate_mi_bits: lt_mi_bits,
        e2e_total_solves: e2e_total,
        e2e_verified_solves: e2e_verified,
        padic_ops_exponent: ols_log_log_slope(&ns_f64, &padic_y),
        bsgs_ops_exponent: ols_log_log_slope(&ns_f64, &bsgs_y),
        rho_ops_exponent: ols_log_log_slope(&ns_f64, &rho_y),
        e2e_rows,
    }
}

fn render_json(
    elapsed_s: f64,
    peak_rss_kb: u64,
    p1: &Panel1Summary,
    p2: &Panel2Summary,
    p3: &Panel3Summary,
    verdict: &str,
    falsifier_triggered: bool,
) -> String {
    let mut s = String::with_capacity(16384);
    s.push_str("{\n");
    s.push_str("  \"experiment_id\": \"PADIC-VALUATION-JET-RAMIFICATION-20261223\",\n");
    s.push_str("  \"master_seed_hex\": \"0x0436000401601223\",\n");
    s.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
    s.push_str(&format!("  \"falsifier_triggered\": {falsifier_triggered},\n"));
    s.push_str(&format!("  \"elapsed_s\": {:.6},\n", elapsed_s));
    s.push_str(&format!("  \"peak_rss_kb\": {peak_rss_kb},\n"));

    // Panel 1
    s.push_str("  \"panel1_idea436\": {\n");
    s.push_str(&format!("    \"total_ordinary_curves\": {},\n", p1.total_ordinary_curves));
    s.push_str(&format!("    \"total_cells\": {},\n", p1.total_cells));
    s.push_str(&format!("    \"torsion_lift_failures\": {},\n", p1.torsion_lift_failures));
    s.push_str(&format!("    \"kernel_perturb_failures\": {},\n", p1.kernel_perturb_failures));
    s.push_str(&format!("    \"total_probes\": {},\n", p1.total_probes));
    s.push_str(&format!("    \"total_nonhit_probes\": {},\n", p1.total_nonhit_probes));
    s.push_str(&format!("    \"total_hit_probes\": {},\n", p1.total_hit_probes));
    s.push_str(&format!("    \"intermediate_valuations\": {},\n", p1.intermediate_valuations));
    s.push_str(&format!("    \"ggm_simulator_mismatches\": {},\n", p1.ggm_simulator_mismatches));
    s.push_str(&format!("    \"d2_samples_total\": {},\n", p1.d2_samples_total));
    s.push_str(&format!("    \"d2_parity_matches\": {},\n", p1.d2_parity_matches));
    s.push_str(&format!("    \"d2_parity_z_abs\": {:.6},\n", p1.d2_parity_z_abs));
    s.push_str(&format!("    \"d2_mi_bits\": {:.6},\n", p1.d2_mi_bits));
    s.push_str(&format!("    \"anomalous_controls_total\": {},\n", p1.anomalous_controls_total));
    s.push_str(&format!("    \"anomalous_1query_recoveries\": {},\n", p1.anomalous_1query_recoveries));
    s.push_str(&format!("    \"stream_a_probes\": {},\n", p1.stream_a_probes));
    s.push_str(&format!("    \"stream_ap_probes\": {},\n", p1.stream_ap_probes));
    s.push_str("    \"precision_rows\": [\n");
    for (idx, r) in p1.prec_rows.iter().enumerate() {
        let comma = if idx + 1 < p1.prec_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"r\": {}, \"cells_tested\": {}, \"torsion_lift_failures\": {}, \"kernel_perturb_failures\": {}, \"blind_probes\": {}, \"hit_probes\": {}, \"intermediate_valuations\": {}, \"nonhit_positive_valuations\": {}, \"hit_exact_r_count\": {}, \"ggm_simulator_mismatches\": {}}}{comma}\n",
            r.r, r.cells_tested, r.torsion_lift_failures, r.kernel_perturb_failures, r.blind_probes, r.hit_probes, r.intermediate_valuations, r.nonhit_positive_valuations, r.hit_exact_r_count, r.ggm_simulator_mismatches
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 2
    s.push_str("  \"panel2_idea004\": {\n");
    s.push_str(&format!("    \"total_ordinary_curves\": {},\n", p2.total_ordinary_curves));
    s.push_str(&format!("    \"total_cells\": {},\n", p2.total_cells));
    s.push_str(&format!("    \"total_triples\": {},\n", p2.total_triples));
    s.push_str(&format!("    \"raw_lift_sensitive_cells\": {},\n", p2.raw_lift_sensitive_cells));
    s.push_str(&format!("    \"raw_additivity_failed_cells\": {},\n", p2.raw_additivity_failed_cells));
    s.push_str(&format!("    \"lift_invariant_nonzero_cells\": {},\n", p2.lift_invariant_nonzero_cells));
    s.push_str(&format!("    \"lift_invariant_nonzero_triples\": {},\n", p2.lift_invariant_nonzero_triples));
    s.push_str(&format!("    \"anomalous_point_lift_invariant_checks\": {},\n", p2.anomalous_point_lift_invariant_checks));
    s.push_str(&format!("    \"anomalous_point_lift_mismatches\": {},\n", p2.anomalous_point_lift_mismatches));
    s.push_str(&format!("    \"anomalous_additive_triples\": {},\n", p2.anomalous_additive_triples));
    s.push_str(&format!("    \"anomalous_additive_failures\": {},\n", p2.anomalous_additive_failures));
    s.push_str(&format!("    \"dual_controls_total\": {},\n", p2.dual_controls_total));
    s.push_str(&format!("    \"dual_control_recoveries\": {},\n", p2.dual_control_recoveries));
    s.push_str(&format!("    \"stream_a_cells\": {},\n", p2.stream_a_cells));
    s.push_str(&format!("    \"stream_ap_cells\": {},\n", p2.stream_ap_cells));
    s.push_str("    \"order_rows\": [\n");
    for (idx, r) in p2.order_rows.iter().enumerate() {
        let comma = if idx + 1 < p2.order_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"h\": {}, \"cells_tested\": {}, \"raw_lift_sensitive_cells\": {}, \"raw_additivity_failed_cells\": {}, \"raw_failed_triples\": {}, \"total_triples\": {}, \"lift_invariant_nonzero_cells\": {}, \"lift_invariant_nonzero_triples\": {}, \"dual_control_tested\": {}, \"dual_control_recoveries\": {}}}{comma}\n",
            r.h, r.cells_tested, r.raw_lift_sensitive_cells, r.raw_additivity_failed_cells, r.raw_failed_triples, r.total_triples, r.lift_invariant_nonzero_cells, r.lift_invariant_nonzero_triples, r.dual_control_tested, r.dual_control_recoveries
        ));
    }
    s.push_str("    ]\n  },\n");

    // Panel 3
    s.push_str("  \"panel3_idea160_and_e2e\": {\n");
    s.push_str(&format!("    \"small_p_curves\": {},\n", p3.small_p_curves));
    s.push_str(&format!("    \"small_p_generators_tested\": {},\n", p3.small_p_generators_tested));
    s.push_str(&format!("    \"small_p_newton_polygon_mismatches\": {},\n", p3.small_p_newton_polygon_mismatches));
    s.push_str(&format!("    \"small_p_radical_ddf_mismatches\": {},\n", p3.small_p_radical_ddf_mismatches));
    s.push_str(&format!("    \"ell_curves\": {},\n", p3.ell_curves));
    s.push_str(&format!("    \"ell_fibers_tested\": {},\n", p3.ell_fibers_tested));
    s.push_str(&format!("    \"ell_ddf_mismatches\": {},\n", p3.ell_ddf_mismatches));
    s.push_str(&format!("    \"functorial_fiber_mi_bits\": {:.6},\n", p3.functorial_fiber_mi_bits));
    s.push_str(&format!("    \"lubin_tate_controls_total\": {},\n", p3.lubin_tate_controls_total));
    s.push_str(&format!("    \"lubin_tate_recoveries\": {},\n", p3.lubin_tate_recoveries));
    s.push_str(&format!("    \"lubin_tate_mi_bits\": {:.6},\n", p3.lubin_tate_mi_bits));
    s.push_str(&format!("    \"e2e_total_solves\": {},\n", p3.e2e_total_solves));
    s.push_str(&format!("    \"e2e_verified_solves\": {},\n", p3.e2e_verified_solves));
    s.push_str(&format!("    \"padic_ops_exponent\": {:.6},\n", p3.padic_ops_exponent));
    s.push_str(&format!("    \"bsgs_ops_exponent\": {:.6},\n", p3.bsgs_ops_exponent));
    s.push_str(&format!("    \"rho_ops_exponent\": {:.6},\n", p3.rho_ops_exponent));
    s.push_str("    \"e2e_rungs\": [\n");
    for (idx, r) in p3.e2e_rows.iter().enumerate() {
        let comma = if idx + 1 < p3.e2e_rows.len() { "," } else { "" };
        s.push_str(&format!(
            "      {{\"bits\": {}, \"p\": {}, \"n_order\": {}, \"targets\": {}, \"verified_padic\": {}, \"verified_bsgs\": {}, \"verified_rho\": {}, \"median_ops30_padic\": {}, \"median_ops30_bsgs\": {}, \"median_ops30_rho\": {}, \"median_ms_padic\": {:.4}, \"median_ms_bsgs\": {:.4}, \"median_ms_rho\": {:.4}, \"stream_a_median_ops30_padic\": {}, \"stream_ap_median_ops30_padic\": {}, \"stream_a_median_ops30_bsgs\": {}, \"stream_ap_median_ops30_bsgs\": {}, \"stream_a_median_ops30_rho\": {}, \"stream_ap_median_ops30_rho\": {}}}{comma}\n",
            r.bits, r.p, r.n_order, r.targets, r.verified_padic, r.verified_bsgs, r.verified_rho,
            r.median_ops30_padic, r.median_ops30_bsgs, r.median_ops30_rho,
            r.median_ms_padic, r.median_ms_bsgs, r.median_ms_rho,
            r.stream_a_median_ops30_padic, r.stream_ap_median_ops30_padic,
            r.stream_a_median_ops30_bsgs, r.stream_ap_median_ops30_bsgs,
            r.stream_a_median_ops30_rho, r.stream_ap_median_ops30_rho
        ));
    }
    s.push_str("    ]\n  }\n");
    s.push_str("}\n");
    s
}

fn main() {
    let mut out_path: Option<PathBuf> = None;
    let args: Vec<String> = env::args().collect();
    let mut idx = 1usize;
    while idx < args.len() {
        if args[idx] == "--out" {
            assert!(idx + 1 < args.len(), "--out requires a path");
            out_path = Some(PathBuf::from(&args[idx + 1]));
            idx += 2;
        } else {
            panic!("unknown argument: {}", args[idx]);
        }
    }

    let t_start = Instant::now();
    let anoms = build_anomalous_control_curves();
    let p1 = run_panel1(&anoms);
    let p2 = run_panel2(&anoms);
    let p3 = run_panel3();
    let elapsed_s = t_start.elapsed().as_secs_f64();
    let peak_rss_kb = read_peak_rss_kb();

    let r20 = p3.e2e_rows.last().expect("20b rung present");
    let falsifier = p1.intermediate_valuations > 0
        || p2.lift_invariant_nonzero_cells > 0
        || p3.functorial_fiber_mi_bits > 0.01
        || p3.padic_ops_exponent <= 0.45
        || r20.median_ops30_padic < r20.median_ops30_rho;

    let triple_confirmed = p1.torsion_lift_failures == 0
        && p1.kernel_perturb_failures == 0
        && p1.intermediate_valuations == 0
        && p1.ggm_simulator_mismatches == 0
        && p1.anomalous_1query_recoveries == 24
        && p2.lift_invariant_nonzero_cells == 0
        && p2.dual_control_recoveries == 160
        && p3.functorial_fiber_mi_bits == 0.0
        && p3.lubin_tate_recoveries == 640
        && p3.e2e_verified_solves == 480
        && p3.padic_ops_exponent >= 0.90
        && r20.median_ops30_rho < r20.median_ops30_bsgs
        && r20.median_ops30_bsgs < r20.median_ops30_padic;

    let verdict = if !falsifier && triple_confirmed {
        "TRIPLE-PADIC-OBSTRUCTION-CONFIRMED-FLAT-VALUATION-JET-ANNIHILATION-FIBER-INVARIANCE"
    } else if falsifier {
        "FALSIFIER-PADIC-PROXIMITY-NONZERO-JET-OR-SCALAR-RAMIFICATION"
    } else {
        "INCONCLUSIVE-GATE-CHECK"
    };

    let json_txt = render_json(elapsed_s, peak_rss_kb, &p1, &p2, &p3, verdict, falsifier);
    if let Some(ref path) = out_path {
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent).expect("create output directory");
        }
        fs::write(path, &json_txt).expect("write measurements.json");
    }

    println!(
        "verdict={verdict} elapsed={elapsed_s:.3}s rss={peak_rss_kb}KiB p1_interm={} p1_ggm_err={} p2_inv_nz={} p3_mi={:.6} e2e={}/{} exp_padic={:.4} 20b_ops(rho/bsgs/padic)={}/{}/{}",
        p1.intermediate_valuations,
        p1.ggm_simulator_mismatches,
        p2.lift_invariant_nonzero_cells,
        p3.functorial_fiber_mi_bits,
        p3.e2e_verified_solves,
        p3.e2e_total_solves,
        p3.padic_ops_exponent,
        r20.median_ops30_rho,
        r20.median_ops30_bsgs,
        r20.median_ops30_padic
    );
}
