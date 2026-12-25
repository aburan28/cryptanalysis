//! Panel 2: Coleman `p`-Adic Abelian Integration `I_Col(S) = int_O^S omega_0` mod `p^3`
//! across:
//!   (2A) 50 ordinary prime-order curves (`10b..18b`, `1,600` canonical torsion lifts +
//!        `1,600` random non-canonical lifts + `1,600` deterministic minimal-integer lifts),
//!   (2B) 48 non-torsion global `E(Q)` rational-point positive controls (`6` rank-1 curves x `8`
//!        good ordinary odd-order primes, `768` scalar recoveries), and
//!   (2C) 24 anomalous `#E(F_p) = p` positive controls (`384` 1-query recoveries).

use crate::arith::{
    add_mod_u64, certify_ordinary_prime_order, count_order_bsgs_odd,
    direct_point_count_fp, find_first_point_fp, gcd_u64, inv_mod_u64, is_prime_u64, legendre_u64,
    mul_mod_u128, mul_mod_u64, pow_u128_exact, sub_mod_u64, FpCurve, FpPoint,
    OpCounter, SplitMix64, ZModPrCurve, ZModPrPoint,
};

#[derive(Clone, Debug)]
pub struct Panel2RungRow {
    pub bits: u32,
    pub curves: usize,
    pub canonical_evals: usize,
    pub canonical_nonzero: usize,
    pub rand_lift_exact_matches: usize,
    pub det_lift_exact_matches: usize,
    pub rand_mi_bits: f64,
    pub rand_abs_z: f64,
    pub det_mi_bits: f64,
    pub det_abs_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2EqCurveRow {
    pub curve_id: &'static str,
    pub a: i64,
    pub b: i64,
    pub gx: i64,
    pub gy: i64,
    pub primes_tested: usize,
    pub nonzero_gen_integrals: usize,
    pub multiples_tested: usize,
    pub additivity_exact_matches: usize,
    pub scalar_recoveries: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub ordinary_curves: usize,
    pub ordinary_canonical_evals: usize,
    pub ordinary_canonical_nonzero_count: usize,
    pub ordinary_canonical_nonzero_curves: usize,
    pub noncanonical_evals_total: usize,
    pub noncanonical_noise_identity_matches: usize,
    pub rand_mi_bits: f64,
    pub rand_abs_z: f64,
    pub det_mi_bits: f64,
    pub det_abs_z: f64,
    pub eq_control_instances: usize,
    pub eq_control_nonzero_gen: usize,
    pub eq_control_multiples: usize,
    pub eq_control_additivity_matches: usize,
    pub eq_control_recoveries: usize,
    pub eq_control_recovery_rate: f64,
    pub anomalous_curves: usize,
    pub anomalous_targets: usize,
    pub anomalous_recoveries: usize,
    pub anomalous_lift_invariance_checks: usize,
    pub anomalous_lift_invariance_matches: usize,
    pub anomalous_recovery_rate: f64,
    pub falsifier_triggered: bool,
    pub rung_rows: Vec<Panel2RungRow>,
    pub eq_rows: Vec<Panel2EqCurveRow>,
}

fn binary_mi_and_abs_z(c: [[usize; 2]; 2]) -> (f64, f64) {
    let n00 = c[0][0] as f64;
    let n01 = c[0][1] as f64;
    let n10 = c[1][0] as f64;
    let n11 = c[1][1] as f64;
    let tot = n00 + n01 + n10 + n11;
    if tot == 0.0 {
        return (0.0, 0.0);
    }
    let px0 = (n00 + n01) / tot;
    let px1 = (n10 + n11) / tot;
    let py0 = (n00 + n10) / tot;
    let py1 = (n01 + n11) / tot;
    let mut mi = 0.0;
    for &(cnt, px, py) in &[
        (n00, px0, py0),
        (n01, px0, py1),
        (n10, px1, py0),
        (n11, px1, py1),
    ] {
        if cnt > 0.0 && px > 0.0 && py > 0.0 {
            let pxy = cnt / tot;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    // Parity-match z-score: matches = n00 + n11 vs Binomial(tot, 0.5)
    let matches = n00 + n11;
    let z = ((matches - 0.5 * tot) / (0.5 * tot.sqrt())).abs();
    (mi.max(0.0), z)
}

fn sample_ordinary_curves_for_rung(
    bits: u32,
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<(FpCurve, FpPoint)> {
    let lo = (1u64 << (bits - 1)) + 1;
    let hi = (1u64 << bits) - 1;
    let mut out = Vec::with_capacity(count);
    let mut used_p = Vec::with_capacity(count);
    for _ in 0..500_000 {
        if out.len() >= count {
            break;
        }
        let span = hi - lo + 1;
        let cand_p = (lo + rng.next_range(span)) | 1;
        if cand_p < lo || cand_p > hi || !is_prime_u64(cand_p) || used_p.contains(&cand_p) {
            continue;
        }
        for _ in 0..32 {
            let a = 1 + rng.next_range(cand_p - 1);
            let b = 1 + rng.next_range(cand_p - 1);
            if let Some((curve, gen)) = certify_ordinary_prime_order(cand_p, a, b) {
                used_p.push(cand_p);
                out.push((curve, gen));
                break;
            }
        }
    }
    assert_eq!(out.len(), count, "expected {count} ordinary curves at {bits}b");
    out
}

/// Build 24 anomalous `#E(F_p) = p` curves across `10b..18b` (`5` each at `10,12,14,16b`, `4` at `18b`)
/// using CM discriminants `D in {-7, -8, -11, -19, -43, -67, -163}` + direct scan completion at `10b`.
fn build_anomalous_controls() -> Vec<(u32, FpCurve, FpPoint)> {
    // Class-number-1 imaginary quadratic orders with j-invariants (excluding D=-3,-4 which have j=0,1728)
    const CM_DATA: [(u64, i128); 7] = [
        (7, -3375),
        (8, 8000),
        (11, -32768),
        (19, -884736),
        (43, -884736000),
        (67, -147197952000),
        (163, -262537412640768000),
    ];
    let spec: [(u32, usize); 5] = [(10, 5), (12, 5), (14, 5), (16, 5), (18, 4)];
    let mut out: Vec<(u32, FpCurve, FpPoint)> = Vec::with_capacity(24);
    let mut dummy = OpCounter::default();

    for &(bits, target_cnt) in &spec {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let mut found_rung = 0usize;

        for &(d, j_int) in &CM_DATA {
            if found_rung >= target_cnt {
                break;
            }
            let mut v = 1u64;
            for _ in 0..200_000 {
                if found_rung >= target_cnt {
                    break;
                }
                let p_opt = if d == 8 {
                    let num = 1u128 + 2 * (v as u128) * (v as u128);
                    if num > 2 * (hi as u128) {
                        break;
                    }
                    if num.is_multiple_of(2) {
                        Some((num / 2) as u64)
                    } else {
                        None
                    }
                } else {
                    let num = 1u128 + (d as u128) * (v as u128) * (v as u128);
                    if num > 4 * (hi as u128) {
                        break;
                    }
                    if (v & 1) == 1 && num.is_multiple_of(4) {
                        Some((num / 4) as u64)
                    } else {
                        None
                    }
                };
                v += if d == 8 { 1 } else { 2 };
                let Some(p) = p_opt else { continue };
                if p < lo || p > hi || !is_prime_u64(p) {
                    continue;
                }
                if out.iter().any(|(_, c, _)| c.p == p) {
                    continue;
                }
                let jm = j_int.rem_euclid(p as i128) as u64;
                let denom = sub_mod_u64(1728 % p, jm, p);
                let Some(denom_inv) = inv_mod_u64(denom, p) else {
                    continue;
                };
                let k = mul_mod_u64(jm, denom_inv, p);
                let mut nonres = 2u64;
                for g in 2..p {
                    if legendre_u64(g, p) == -1 {
                        nonres = g;
                        break;
                    }
                }
                for &tw in &[1u64, nonres] {
                    let tw2 = mul_mod_u64(tw, tw, p);
                    let tw3 = mul_mod_u64(tw2, tw, p);
                    let a = mul_mod_u64(mul_mod_u64(3 % p, k, p), tw2, p);
                    let b = mul_mod_u64(mul_mod_u64(2 % p, k, p), tw3, p);
                    if a == 0 || b == 0 {
                        continue;
                    }
                    let c = FpCurve { p, a, b, order: p };
                    if let Some(pt) = find_first_point_fp(p, a, b) {
                        if c.smul(p, pt, &mut dummy) == FpPoint::Infinity {
                            out.push((bits, c, pt));
                            found_rung += 1;
                            break;
                        }
                    }
                }
            }
        }

        // Deterministic direct completion for small rungs if needed
        if found_rung < target_cnt && hi < 2048 {
            let mut p = lo | 1;
            for _ in 0..1024 {
                if p > hi || found_rung >= target_cnt {
                    break;
                }
                if is_prime_u64(p) && !out.iter().any(|(_, c, _)| c.p == p) {
                    let a = 1u64;
                    for b in 1..p {
                        let b2 = mul_mod_u64(b, b, p);
                        if add_mod_u64(4 % p, mul_mod_u64(27 % p, b2, p), p) == 0 {
                            continue;
                        }
                        if direct_point_count_fp(p, a, b) == p {
                            if let Some(pt) = find_first_point_fp(p, a, b) {
                                let c = FpCurve { p, a, b, order: p };
                                if c.smul(p, pt, &mut dummy) == FpPoint::Infinity {
                                    out.push((bits, c, pt));
                                    found_rung += 1;
                                    break;
                                }
                            }
                        }
                    }
                }
                p += 2;
            }
        }
        assert_eq!(found_rung, target_cnt, "expected {target_cnt} anomalous curves at {bits}b");
    }
    out
}

pub fn run_panel2() -> Panel2Result {
    let mut rng_ord = SplitMix64::new(2026122561);
    let mut rng_lift = SplitMix64::new(2026122562);
    let mut rng_anom = SplitMix64::new(2026122564);
    let mut dummy = OpCounter::default();

    // =========================================================================
    // Sub-experiment 2A: 50 ordinary prime-order curves (10b..18b, 10/rung)
    // =========================================================================
    let rungs = [10u32, 12, 14, 16, 18];
    let mut rung_rows = Vec::with_capacity(5);
    let mut total_ord_curves = 0usize;
    let mut total_canon_evals = 0usize;
    let mut total_canon_nonzero = 0usize;
    let mut total_canon_nonzero_curves = 0usize;
    let mut total_noncanon_evals = 0usize;
    let mut total_noncanon_matches = 0usize;
    let mut pooled_rand_ct = [[0usize; 2]; 2];
    let mut pooled_det_ct = [[0usize; 2]; 2];

    for &bits in &rungs {
        let curves = sample_ordinary_curves_for_rung(bits, 10, &mut rng_ord);
        let mut r_canon_evals = 0usize;
        let mut r_canon_nonzero = 0usize;
        let mut r_rand_matches = 0usize;
        let mut r_det_matches = 0usize;
        let mut rand_ct = [[0usize; 2]; 2];
        let mut det_ct = [[0usize; 2]; 2];

        for (curve, gen) in &curves {
            total_ord_curves += 1;
            let p = curve.p;
            let pu = p as u128;
            let n_order = curve.order;
            let zcurve = ZModPrCurve::new(p, 4, curve.a as u128, curve.b as u128);
            let mut curve_had_nonzero = false;

            for _t in 0..32 {
                let x_secret = 1 + rng_lift.next_range(n_order - 1);
                let q_fp = curve.smul(x_secret, *gen, &mut dummy);
                let FpPoint::Affine { x: qx, y: qy } = q_fp else {
                    panic!("nonzero multiple cannot be infinity");
                };

                // 1. Canonical Hensel torsion lift S_hat in E(Z/p^3 Z)[N]
                let s_hat = zcurve.canonical_torsion_lift(n_order, qx, qy);
                let i_hat = zcurve.coleman_integral_ordinary(n_order, s_hat, 3);
                r_canon_evals += 1;
                total_canon_evals += 1;
                if i_hat != 0 {
                    r_canon_nonzero += 1;
                    total_canon_nonzero += 1;
                    curve_had_nonzero = true;
                }

                // 2. Random non-canonical lift S_tilde_rand = S_hat + D
                let u1 = 1 + rng_lift.next_range(p - 1);
                let u2 = rng_lift.next_range(p);
                let x_rand = (qx as u128) + (u1 as u128) * pu + (u2 as u128) * pu * pu;
                let s_rand = zcurve.hensel_lift_with_x(x_rand, qy);
                let i_rand = zcurve.coleman_integral_ordinary(n_order, s_rand, 3);
                let diff_rand = zcurve.add(s_rand, zcurve.neg(s_hat));
                let z_diff_rand = zcurve.formal_uniformizer(diff_rand, 3);
                let log_diff_rand = zcurve.formal_log(z_diff_rand, 3);
                total_noncanon_evals += 1;
                if i_rand == log_diff_rand {
                    r_rand_matches += 1;
                    total_noncanon_matches += 1;
                }
                let bx = (x_secret & 1) as usize;
                let bi_rand = ((i_rand / pu) & 1) as usize;
                rand_ct[bx][bi_rand] += 1;
                pooled_rand_ct[bx][bi_rand] += 1;

                // 3. Deterministic minimal-integer lift S_tilde_det (x_lift = qx in [0..p-1])
                let s_det = zcurve.hensel_lift_with_x(qx as u128, qy);
                let i_det = zcurve.coleman_integral_ordinary(n_order, s_det, 3);
                let diff_det = zcurve.add(s_det, zcurve.neg(s_hat));
                let z_diff_det = zcurve.formal_uniformizer(diff_det, 3);
                let log_diff_det = zcurve.formal_log(z_diff_det, 3);
                total_noncanon_evals += 1;
                if i_det == log_diff_det {
                    r_det_matches += 1;
                    total_noncanon_matches += 1;
                }
                let bi_det = ((i_det / pu) & 1) as usize;
                det_ct[bx][bi_det] += 1;
                pooled_det_ct[bx][bi_det] += 1;
            }
            if curve_had_nonzero {
                total_canon_nonzero_curves += 1;
            }
        }

        let (rand_mi_bits, rand_abs_z) = binary_mi_and_abs_z(rand_ct);
        let (det_mi_bits, det_abs_z) = binary_mi_and_abs_z(det_ct);
        rung_rows.push(Panel2RungRow {
            bits,
            curves: curves.len(),
            canonical_evals: r_canon_evals,
            canonical_nonzero: r_canon_nonzero,
            rand_lift_exact_matches: r_rand_matches,
            det_lift_exact_matches: r_det_matches,
            rand_mi_bits,
            rand_abs_z,
            det_mi_bits,
            det_abs_z,
        });
    }

    let (rand_mi_bits, rand_abs_z) = binary_mi_and_abs_z(pooled_rand_ct);
    let (det_mi_bits, det_abs_z) = binary_mi_and_abs_z(pooled_det_ct);

    // =========================================================================
    // Sub-experiment 2B: Non-torsion global E(Q) positive control (6 curves x 8 primes)
    // =========================================================================
    const EQ_CONTROLS: [(&str, i64, i64, i64, i64); 6] = [
        ("eq_m1_p1", -1, 1, 1, 1),
        ("eq_p1_p1", 1, 1, 0, 1),
        ("eq_m2_p2", -2, 2, 1, 1),
        ("eq_p2_p1", 2, 1, 0, 1),
        ("eq_m3_p3", -3, 3, 1, 1),
        ("eq_m4_p4", -4, 4, 0, 2),
    ];

    let mut eq_rows = Vec::with_capacity(6);
    let mut eq_instances = 0usize;
    let mut eq_nonzero_gen = 0usize;
    let mut eq_multiples = 0usize;
    let mut eq_additivity = 0usize;
    let mut eq_recoveries = 0usize;

    for &(cid, a_z, b_z, gx_z, gy_z) in &EQ_CONTROLS {
        let mut p_tested = 0usize;
        let mut nz_gen = 0usize;
        let mut mults = 0usize;
        let mut add_ok = 0usize;
        let mut rec_ok = 0usize;
        let delta_abs = (4 * a_z * a_z * a_z + 27 * b_z * b_z).unsigned_abs();

        let mut p = 1009u64;
        for _ in 0..32_000 {
            if p_tested >= 8 || p > 65_521 {
                break;
            }
            if !is_prime_u64(p) || delta_abs.is_multiple_of(p) {
                p += 2;
                continue;
            }
            let a_fp = a_z.rem_euclid(p as i64) as u64;
            let b_fp = b_z.rem_euclid(p as i64) as u64;
            let Some(n_order) = count_order_bsgs_odd(p, a_fp, b_fp) else {
                p += 2;
                continue;
            };
            let trace_t = (p as i64) + 1 - (n_order as i64);
            if trace_t == 0 || gcd_u64(n_order, p) != 1 {
                p += 2;
                continue;
            }
            let p4 = pow_u128_exact(p, 4);
            let p3 = pow_u128_exact(p, 3);
            let p2 = pow_u128_exact(p, 2);
            let pu = p as u128;
            let a_m = (a_z as i128).rem_euclid(p4 as i128) as u128;
            let b_m = (b_z as i128).rem_euclid(p4 as i128) as u128;
            let gx_m = (gx_z as i128).rem_euclid(p4 as i128) as u128;
            let gy_m = (gy_z as i128).rem_euclid(p4 as i128) as u128;
            let zcurve = ZModPrCurve::new(p, 4, a_m, b_m);
            let g_pt = ZModPrPoint {
                x: gx_m,
                y: gy_m,
                z: 1,
            };
            debug_assert!(zcurve.is_on_curve(g_pt));
            let i_g = zcurve.coleman_integral_ordinary(n_order, g_pt, 3);
            if i_g.is_multiple_of(p2) {
                p += 2;
                continue;
            }

            // Ensure all 16 multiples k in 2..=17 have p-integral affine reduction (Z != 0 mod p)
            let mut k_pts = Vec::with_capacity(16);
            let mut all_integral = true;
            for k in 2u64..=17 {
                let qk = zcurve.smul(k, g_pt);
                if qk.z.is_multiple_of(pu) {
                    all_integral = false;
                    break;
                }
                k_pts.push((k, qk));
            }
            if !all_integral {
                p += 2;
                continue;
            }

            p_tested += 1;
            eq_instances += 1;
            nz_gen += 1;
            eq_nonzero_gen += 1;

            let c_g = ((i_g / pu) % pu) as u64;
            let inv_cg = inv_mod_u64(c_g, p).expect("I_Col(G_Q)/p unit mod p");

            for (k, qk) in k_pts {
                mults += 1;
                eq_multiples += 1;
                let i_qk = zcurve.coleman_integral_ordinary(n_order, qk, 3);
                let exp_i_qk = mul_mod_u128(k as u128, i_g, p3);
                if i_qk == exp_i_qk {
                    add_ok += 1;
                    eq_additivity += 1;
                }
                let c_qk = ((i_qk / pu) % pu) as u64;
                let k_rec = mul_mod_u64(c_qk, inv_cg, p);
                if k_rec == (k % p) {
                    rec_ok += 1;
                    eq_recoveries += 1;
                }
            }
            p += 2;
        }
        assert_eq!(p_tested, 8, "expected 8 good ordinary primes for E(Q) curve {cid}");
        eq_rows.push(Panel2EqCurveRow {
            curve_id: cid,
            a: a_z,
            b: b_z,
            gx: gx_z,
            gy: gy_z,
            primes_tested: p_tested,
            nonzero_gen_integrals: nz_gen,
            multiples_tested: mults,
            additivity_exact_matches: add_ok,
            scalar_recoveries: rec_ok,
        });
    }

    // =========================================================================
    // Sub-experiment 2C: Anomalous `#E(F_p) = p` Smart-Satoh-Araki-Semaev control
    // =========================================================================
    let anom_curves = build_anomalous_controls();
    let mut anom_targets = 0usize;
    let mut anom_recoveries = 0usize;
    let mut anom_inv_checks = 0usize;
    let mut anom_inv_matches = 0usize;

    for (_bits, curve, gen) in &anom_curves {
        let p = curve.p;
        let pu = p as u128;
        let FpPoint::Affine { x: px, y: py } = *gen else {
            panic!("anomalous generator affine");
        };
        // Pick a non-canonical lift of E over Z/p^4 Z (shift a by +p if trivial lift is canonical)
        let mut zcurve = ZModPrCurve::new(p, 4, curve.a as u128, curve.b as u128);
        let p_lift = zcurve.hensel_lift_with_x(px as u128, py);
        let pp_lift = zcurve.smul(p, p_lift);
        let z_pp = zcurve.formal_uniformizer(pp_lift, 3);
        let mut i_p = zcurve.formal_log(z_pp, 3);
        if i_p.is_multiple_of(pu * pu) {
            zcurve = ZModPrCurve::new(p, 4, (curve.a as u128) + pu, curve.b as u128);
            let p_lift2 = zcurve.hensel_lift_with_x(px as u128, py);
            let pp_lift2 = zcurve.smul(p, p_lift2);
            i_p = zcurve.formal_log(zcurve.formal_uniformizer(pp_lift2, 3), 3);
        }
        let cp = ((i_p / pu) % pu) as u64;
        let inv_cp = inv_mod_u64(cp, p).expect("non-canonical anomalous lift has unit slope");

        for _ in 0..16 {
            anom_targets += 1;
            let x_secret = 1 + rng_anom.next_range(p - 1);
            let q_fp = curve.smul(x_secret, *gen, &mut dummy);
            let FpPoint::Affine { x: qx, y: qy } = q_fp else {
                panic!("anomalous target affine");
            };
            let q_lift1 = zcurve.hensel_lift_with_x(qx as u128, qy);
            let pq1 = zcurve.smul(p, q_lift1);
            let iq1 = zcurve.formal_log(zcurve.formal_uniformizer(pq1, 3), 3);
            let cq1 = ((iq1 / pu) % pu) as u64;
            let x_rec = mul_mod_u64(cq1, inv_cp, p);
            if x_rec == x_secret {
                anom_recoveries += 1;
            }

            // Verify lift-independence using a second distinct lift x_q + u*p
            let u = 1 + rng_anom.next_range(p - 1);
            let q_lift2 = zcurve.hensel_lift_with_x((qx as u128) + (u as u128) * pu, qy);
            let pq2 = zcurve.smul(p, q_lift2);
            let iq2 = zcurve.formal_log(zcurve.formal_uniformizer(pq2, 3), 3);
            let cq2 = ((iq2 / pu) % pu) as u64;
            anom_inv_checks += 1;
            if cq1 == cq2 {
                anom_inv_matches += 1;
            }
        }
    }

    let eq_control_recovery_rate = (eq_recoveries as f64) / (eq_multiples as f64);
    let anomalous_recovery_rate = (anom_recoveries as f64) / (anom_targets as f64);

    let falsifier_triggered = total_canon_nonzero != 0
        || total_noncanon_matches != total_noncanon_evals
        || rand_mi_bits >= 0.01
        || rand_abs_z >= 3.0
        || det_mi_bits >= 0.01
        || det_abs_z >= 3.0
        || eq_recoveries != eq_multiples
        || eq_additivity != eq_multiples
        || anom_recoveries != anom_targets
        || anom_inv_matches != anom_inv_checks;

    Panel2Result {
        ordinary_curves: total_ord_curves,
        ordinary_canonical_evals: total_canon_evals,
        ordinary_canonical_nonzero_count: total_canon_nonzero,
        ordinary_canonical_nonzero_curves: total_canon_nonzero_curves,
        noncanonical_evals_total: total_noncanon_evals,
        noncanonical_noise_identity_matches: total_noncanon_matches,
        rand_mi_bits,
        rand_abs_z,
        det_mi_bits,
        det_abs_z,
        eq_control_instances: eq_instances,
        eq_control_nonzero_gen: eq_nonzero_gen,
        eq_control_multiples: eq_multiples,
        eq_control_additivity_matches: eq_additivity,
        eq_control_recoveries: eq_recoveries,
        eq_control_recovery_rate,
        anomalous_curves: anom_curves.len(),
        anomalous_targets: anom_targets,
        anomalous_recoveries: anom_recoveries,
        anomalous_lift_invariance_checks: anom_inv_checks,
        anomalous_lift_invariance_matches: anom_inv_matches,
        anomalous_recovery_rate,
        falsifier_triggered,
        rung_rows,
        eq_rows,
    }
}


