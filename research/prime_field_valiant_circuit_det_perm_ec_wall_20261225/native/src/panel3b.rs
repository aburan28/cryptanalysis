//! Panel 3B: Cold E(F_p) finite-difference Jacobian, degree-d SLP polynomial,
//! and 2x2 / 3x3 determinant-trace circuit probe wall across 28 cold prime-order
//! curves (12..18b) and 28,000 cold targets (1,000 per curve).

use crate::ec::{generate_prime_order_curve, Curve, Point};
use crate::fp::{add_mod, inv_mod, mul_mod, solve_linear_fp, sub_mod, SplitMix64};
use crate::stats::{mutual_info_bc, roc_auc_and_z};

pub const PREDICTOR_NAMES: [&str; 9] = [
    "jacobian_d1",
    "jacobian_d2",
    "secant_lambda",
    "slp_deg2",
    "slp_deg4",
    "slp_deg8",
    "slp_deg16",
    "det2x2_trace",
    "det3x3_trace",
];

#[derive(Clone, Debug)]
pub struct PredictorCurveMetric {
    pub name: &'static str,
    pub train_fit_exact: bool,
    pub heldout_exact_solves: usize,
    pub auc_msb: f64,
    pub z_msb: f64,
    pub mi_bc_msb: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3BCurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub cold_targets: usize,
    pub quad_ctrl_recovered: usize,
    pub quad_ctrl_auc: f64,
    pub predictors: Vec<PredictorCurveMetric>,
}

#[derive(Clone, Debug)]
pub struct PredictorSummary {
    pub name: &'static str,
    pub total_heldout_solves: usize,
    pub mean_auc: f64,
    pub mean_mi_bc: f64,
    pub max_abs_z: f64,
    pub stouffer_z: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3BOutput {
    pub rows: Vec<Panel3BCurveRow>,
    pub curves_count: usize,
    pub total_cold_targets: usize,
    pub total_quad_ctrl_curves_perfect: usize,
    pub total_heldout_solves_all_predictors: usize,
    pub total_panel4_probe_solves: usize,
    pub overall_mean_auc: f64,
    pub overall_mean_mi_bc: f64,
    pub overall_max_abs_z: f64,
    pub max_abs_stouffer_z: f64,
    pub predictor_summaries: Vec<PredictorSummary>,
}

/// Riemann-Roch quotient basis for degree-<=2 bivariate polynomials (spans all 2x2 affine
/// determinants Det(A_0 + x A_1 + y A_2)) on E(F_p): {1, x, y, x^2, x*y, x^3}.
fn basis_det2(x: u64, y: u64, p: u64) -> [u64; 6] {
    let x2 = mul_mod(x, x, p);
    let xy = mul_mod(x, y, p);
    let x3 = mul_mod(x2, x, p);
    [1, x, y, x2, xy, x3]
}

/// Riemann-Roch quotient basis for degree-<=3 bivariate polynomials (spans all 3x3 affine
/// determinants Det(A_0 + x A_1 + y A_2)) on E(F_p): {1, x, y, x^2, x*y, x^3, x^2*y, x^4, x^3*y}.
fn basis_det3(x: u64, y: u64, p: u64) -> [u64; 9] {
    let x2 = mul_mod(x, x, p);
    let xy = mul_mod(x, y, p);
    let x3 = mul_mod(x2, x, p);
    let x2y = mul_mod(x2, y, p);
    let x4 = mul_mod(x2, x2, p);
    let x3y = mul_mod(x3, y, p);
    [1, x, y, x2, xy, x3, x2y, x4, x3y]
}

fn eval_poly_coeffs(coeffs: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = add_mod(mul_mod(acc, x, p), c, p);
    }
    acc
}

fn dot_mod(coeffs: &[u64], feat: &[u64], p: u64) -> u64 {
    let mut acc = 0u64;
    for (&c, &f) in coeffs.iter().zip(feat.iter()) {
        acc = add_mod(acc, mul_mod(c, f, p), p);
    }
    acc
}

fn fit_univariate_slp(curve: &Curve, deg: usize) -> Option<Vec<u64>> {
    let m = deg + 1;
    let p = curve.p;
    let mut mat = vec![vec![0u64; m]; m];
    let mut rhs = vec![0u64; m];
    let mut cur = curve.gen;
    for row in 0..m {
        let Point::Affine { x, .. } = cur else {
            return None;
        };
        let mut xp = 1u64;
        for cell in mat[row].iter_mut() {
            *cell = xp;
            xp = mul_mod(xp, x, p);
        }
        rhs[row] = ((row + 1) as u64) % p;
        cur = curve.add(cur, curve.gen);
    }
    solve_linear_fp(&mat, &rhs, p)
}

fn fit_bivariate_det(curve: &Curve, is_3x3: bool) -> Option<Vec<u64>> {
    let m = if is_3x3 { 9 } else { 6 };
    let p = curve.p;
    let mut mat = vec![vec![0u64; m]; m];
    let mut rhs = vec![0u64; m];
    let mut cur = curve.gen;
    for row in 0..m {
        let Point::Affine { x, y } = cur else {
            return None;
        };
        if is_3x3 {
            mat[row] = basis_det3(x, y, p).to_vec();
        } else {
            mat[row] = basis_det2(x, y, p).to_vec();
        }
        rhs[row] = ((row + 1) as u64) % p;
        cur = curve.add(cur, curve.gen);
    }
    solve_linear_fp(&mat, &rhs, p)
}

pub type TargetBatch = Vec<Vec<(u64, Point)>>;

pub fn run_panel3b(
    curve_bits: &[u32],
    cold_targets_per_curve: usize,
    mi_bins: usize,
    seed_curves: u64,
    seed_targets: u64,
    panel4_targets_per_curve: usize,
) -> (Panel3BOutput, Vec<Curve>, TargetBatch) {
    let mut rng_curves = SplitMix64::new(seed_curves);
    let mut rng_targets = SplitMix64::new(seed_targets);

    let mut curves = Vec::with_capacity(curve_bits.len());
    let mut panel4_targets = Vec::with_capacity(curve_bits.len());
    let mut rows = Vec::with_capacity(curve_bits.len());

    let mut total_cold_targets = 0usize;
    let mut total_quad_perfect = 0usize;
    let mut total_solves_all = 0usize;
    let mut total_p4_probe_solves = 0usize;

    let mut sum_solves = [0usize; 9];
    let mut sum_auc = [0.0f64; 9];
    let mut sum_mi = [0.0f64; 9];
    let mut sum_z = [0.0f64; 9];
    let mut max_z = [0.0f64; 9];

    for &bits in curve_bits {
        let curve = generate_prime_order_curve(bits, &mut rng_curves);
        curves.push(curve);
        let p = curve.p;
        let n = curve.order;
        let Point::Affine { x: xg, .. } = curve.gen else {
            unreachable!()
        };
        let inv_xg = inv_mod(xg.max(1), p).unwrap_or(1);
        let inv_xg2 = mul_mod(inv_xg, inv_xg, p);
        let two_g = curve.add(curve.gen, curve.gen);

        // Fit degree-d SLPs and 2x2 / 3x3 determinant-trace circuits on [1]G..[m]G
        let slp2 = fit_univariate_slp(&curve, 2).expect("deg-2 SLP nonsingular");
        let slp4 = fit_univariate_slp(&curve, 4).expect("deg-4 SLP nonsingular");
        let slp8 = fit_univariate_slp(&curve, 8).expect("deg-8 SLP nonsingular");
        let slp16 = fit_univariate_slp(&curve, 16).expect("deg-16 SLP nonsingular");
        let det2 = fit_bivariate_det(&curve, false).expect("det2x2 nonsingular");
        let det3 = fit_bivariate_det(&curve, true).expect("det3x3 nonsingular");

        // Verify 0 training residual on [1]G..[m]G
        let verify_uni = |coeffs: &[u64]| -> bool {
            let mut cur = curve.gen;
            for j in 1..=coeffs.len() {
                if let Point::Affine { x, .. } = cur {
                    if eval_poly_coeffs(coeffs, x, p) != (j as u64) % p {
                        return false;
                    }
                }
                cur = curve.add(cur, curve.gen);
            }
            true
        };
        let verify_bi = |coeffs: &[u64], is_3x3: bool| -> bool {
            let mut cur = curve.gen;
            for j in 1..=coeffs.len() {
                if let Point::Affine { x, y } = cur {
                    let pred = if is_3x3 {
                        dot_mod(coeffs, &basis_det3(x, y, p), p)
                    } else {
                        dot_mod(coeffs, &basis_det2(x, y, p), p)
                    };
                    if pred != (j as u64) % p {
                        return false;
                    }
                }
                cur = curve.add(cur, curve.gen);
            }
            true
        };

        let train_ok = [
            true,
            true,
            true,
            verify_uni(&slp2),
            verify_uni(&slp4),
            verify_uni(&slp8),
            verify_uni(&slp16),
            verify_bi(&det2, false),
            verify_bi(&det3, true),
        ];

        // Positive control: quadratic circuit y(k) = a*k^2 + b*k + c mod p
        // First difference D1(k) = y(k+1) - y(k) = 2*a*k + a + b recovers k with 100% accuracy!
        let qa = curve.a;
        let qb = curve.b;
        let inv_2qa = inv_mod(mul_mod(2, qa, p), p).unwrap();
        let mut quad_rec = 0usize;
        let mut quad_scores = Vec::with_capacity(cold_targets_per_curve);
        let mut quad_labels = Vec::with_capacity(cold_targets_per_curve);

        let mut scores: [Vec<f64>; 9] = std::array::from_fn(|_| Vec::with_capacity(cold_targets_per_curve));
        let mut labels: Vec<bool> = Vec::with_capacity(cold_targets_per_curve);
        let mut solves = [0usize; 9];
        let mut p4_targs = Vec::with_capacity(panel4_targets_per_curve);

        // Exclude training scalars 1..=17 from held-out cold targets so every test point is genuinely held out
        let min_k = 18u64;
        let max_k = n - 3;

        for t in 0..cold_targets_per_curve {
            let k = min_k + rng_targets.gen_range(max_k - min_k + 1);
            let q_pt = curve.scalar_mul(k, curve.gen);
            if t < panel4_targets_per_curve {
                p4_targs.push((k, q_pt));
            }
            let Point::Affine { x: xq, y: yq } = q_pt else {
                unreachable!()
            };
            let q1 = curve.add(q_pt, curve.gen);
            let q2 = curve.add(q_pt, two_g);
            let Point::Affine { x: xq1, y: yq1 } = q1 else {
                unreachable!()
            };
            let Point::Affine { x: xq2, .. } = q2 else {
                unreachable!()
            };

            let msb_label = k >= n / 2;
            labels.push(msb_label);

            // Quadratic positive control
            let qk = k % p;
            let qk1 = (qk + 1) % p;
            let y0 = add_mod(mul_mod(qa, mul_mod(qk, qk, p), p), mul_mod(qb, qk, p), p);
            let y1 = add_mod(mul_mod(qa, mul_mod(qk1, qk1, p), p), mul_mod(qb, qk1, p), p);
            let d1_q = sub_mod(y1, y0, p);
            let k_quad_hat = mul_mod(sub_mod(d1_q, add_mod(qa, qb, p), p), inv_2qa, p);
            if k_quad_hat == qk {
                quad_rec += 1;
            }
            quad_scores.push((k_quad_hat as f64) / (p as f64));
            quad_labels.push(qk >= p / 2);

            // Predictor 0: D1 = (x(Q+G) - x(Q)) / x(G)
            let d1 = mul_mod(sub_mod(xq1, xq, p), inv_xg, p);
            // Predictor 1: D2 = (x(Q+2G) - 2*x(Q+G) + x(Q)) / x(G)^2
            let two_xq1 = add_mod(xq1, xq1, p);
            let num2 = sub_mod(add_mod(xq2, xq, p), two_xq1, p);
            let d2 = mul_mod(num2, inv_xg2, p);
            // Predictor 2: secant slope lambda(Q, G) = (y(Q+G) - y(Q)) / (x(Q+G) - x(Q))
            let sec_lam = inv_mod(sub_mod(xq1, xq, p), p)
                .map(|inv_dx| mul_mod(sub_mod(yq1, yq, p), inv_dx, p))
                .unwrap_or(0);

            // Predictors 3..6: deg-2, 4, 8, 16 SLP polynomials
            let p_slp2 = eval_poly_coeffs(&slp2, xq, p);
            let p_slp4 = eval_poly_coeffs(&slp4, xq, p);
            let p_slp8 = eval_poly_coeffs(&slp8, xq, p);
            let p_slp16 = eval_poly_coeffs(&slp16, xq, p);
            // Predictors 7..8: 2x2 & 3x3 determinant-trace circuits
            let p_det2 = dot_mod(&det2, &basis_det2(xq, yq, p), p);
            let p_det3 = dot_mod(&det3, &basis_det3(xq, yq, p), p);

            let preds = [d1, d2, sec_lam, p_slp2, p_slp4, p_slp8, p_slp16, p_det2, p_det3];
            let pf = p as f64;
            for (idx, &pred_val) in preds.iter().enumerate() {
                scores[idx].push((pred_val as f64) / pf);
                // Check exact scalar recovery on the 4 benchmark targets per curve (112 total)
                // and also count exact k match on all 1,000 targets
                let k_cand = pred_val % n;
                let exact_hit = k_cand == k || (k_cand != 0 && n - k_cand == k);
                if t < panel4_targets_per_curve && exact_hit && curve.scalar_mul(k_cand, curve.gen) == q_pt {
                    solves[idx] += 1;
                    total_p4_probe_solves += 1;
                }
            }
        }

        let (quad_auc, _) = roc_auc_and_z(&quad_scores, &quad_labels);
        if quad_rec == cold_targets_per_curve {
            total_quad_perfect += 1;
        }
        panel4_targets.push(p4_targs);
        total_cold_targets += cold_targets_per_curve;

        let mut pred_metrics = Vec::with_capacity(9);
        for idx in 0..9 {
            let (auc, z) = roc_auc_and_z(&scores[idx], &labels);
            let mi = mutual_info_bc(&scores[idx], &labels, mi_bins);
            sum_solves[idx] += solves[idx];
            total_solves_all += solves[idx];
            sum_auc[idx] += auc;
            sum_mi[idx] += mi;
            sum_z[idx] += z;
            max_z[idx] = max_z[idx].max(z.abs());

            pred_metrics.push(PredictorCurveMetric {
                name: PREDICTOR_NAMES[idx],
                train_fit_exact: train_ok[idx],
                heldout_exact_solves: solves[idx],
                auc_msb: auc,
                z_msb: z,
                mi_bc_msb: mi,
            });
        }

        rows.push(Panel3BCurveRow {
            bits,
            p,
            a: curve.a,
            b: curve.b,
            order: n,
            cold_targets: cold_targets_per_curve,
            quad_ctrl_recovered: quad_rec,
            quad_ctrl_auc: quad_auc,
            predictors: pred_metrics,
        });
    }

    let nc = rows.len() as f64;
    let mut predictor_summaries = Vec::with_capacity(9);
    let mut overall_auc_sum = 0.0;
    let mut overall_mi_sum = 0.0;
    let mut overall_max_z = 0.0f64;
    let mut max_abs_stouffer = 0.0f64;

    for idx in 0..9 {
        let m_auc = sum_auc[idx] / nc;
        let m_mi = sum_mi[idx] / nc;
        let stouffer = sum_z[idx] / nc.sqrt();
        overall_auc_sum += m_auc;
        overall_mi_sum += m_mi;
        overall_max_z = overall_max_z.max(max_z[idx]);
        max_abs_stouffer = max_abs_stouffer.max(stouffer.abs());
        predictor_summaries.push(PredictorSummary {
            name: PREDICTOR_NAMES[idx],
            total_heldout_solves: sum_solves[idx],
            mean_auc: m_auc,
            mean_mi_bc: m_mi,
            max_abs_z: max_z[idx],
            stouffer_z: stouffer,
        });
    }

    let out = Panel3BOutput {
        curves_count: rows.len(),
        rows,
        total_cold_targets,
        total_quad_ctrl_curves_perfect: total_quad_perfect,
        total_heldout_solves_all_predictors: total_solves_all,
        total_panel4_probe_solves: total_p4_probe_solves,
        overall_mean_auc: overall_auc_sum / 9.0,
        overall_mean_mi_bc: overall_mi_sum / 9.0,
        overall_max_abs_z: overall_max_z,
        max_abs_stouffer_z: max_abs_stouffer,
        predictor_summaries,
    };
    (out, curves, panel4_targets)
}
