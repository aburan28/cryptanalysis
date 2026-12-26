#![forbid(unsafe_code)]

use crate::{
    legendre, mod_add, mod_mul, mod_sub, roc_auc, sample_prime_order_curve, solve_linear_system,
    welch_z, EcCurve, EcPoint, SplitMix64,
};

/// Exact Semaev S_3(x1, x2, x3) mod p for short Weierstrass curve y^2 = x^3 + a*x + b.
pub fn semaev_s3(curve: &EcCurve, x1: u64, x2: u64, x3: u64) -> u64 {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let dx = mod_sub(x1, x2, p);
    let dx2 = mod_mul(dx, dx, p);
    let x3_2 = mod_mul(x3, x3, p);
    let term2 = mod_mul(dx2, x3_2, p);

    let sum12 = mod_add(x1, x2, p);
    let prod12 = mod_mul(x1, x2, p);
    let inner = mod_add(mod_mul(sum12, mod_add(prod12, a, p), p), mod_mul(2, b, p), p);
    let term1 = mod_mul(mod_mul(2, inner, p), x3, p);

    let pm_a = mod_sub(prod12, a, p);
    let c0 = mod_sub(mod_mul(pm_a, pm_a, p), mod_mul(mod_mul(4, b, p), sum12, p), p);
    mod_add(mod_sub(term2, term1, p), c0, p)
}

/// 3-point secant determinant det([[1, xA, yA], [1, xB, yB], [1, xC, yC]]) mod p.
pub fn secant_det_mod(p: u64, xa: u64, ya: u64, xb: u64, yb: u64, xc: u64, yc: u64) -> u64 {
    let t1 = mod_mul(mod_sub(xb, xa, p), mod_sub(yc, ya, p), p);
    let t2 = mod_mul(mod_sub(xc, xa, p), mod_sub(yb, ya, p), p);
    mod_sub(t1, t2, p)
}

fn circ_dist(u: u64, v: u64, p: u64) -> u64 {
    let d = u.abs_diff(v);
    d.min(p - d)
}

/// Degree <= 2 feature expansion of 6 normalized coordinates u in [-1, 1]^6 => 28 features.
fn deg2_features(u: [f64; 6]) -> [f64; 28] {
    let mut f = [0.0f64; 28];
    f[0] = 1.0;
    let mut idx = 1;
    for &v in &u {
        f[idx] = v;
        idx += 1;
    }
    for i in 0..6 {
        for j in i..6 {
            f[idx] = u[i] * u[j];
            idx += 1;
        }
    }
    f
}

/// Degree <= 2 feature expansion of 4 normalized coordinates (xA, yA, xB, yB) => 15 features
/// for out-of-sample approximate-CDH regression predicting x(C)/p.
fn deg2_features_ab(u: [f64; 4]) -> [f64; 15] {
    let mut f = [0.0f64; 15];
    f[0] = 1.0;
    let mut idx = 1;
    for &v in &u {
        f[idx] = v;
        idx += 1;
    }
    for i in 0..4 {
        for j in i..4 {
            f[idx] = u[i] * u[j];
            idx += 1;
        }
    }
    f
}

fn fit_ridge_28(xs: &[[f64; 28]], ys: &[f64], lambda: f64) -> [f64; 28] {
    let d = 28;
    let mut a = vec![vec![0.0f64; d]; d];
    let mut b = vec![0.0f64; d];
    for (row, &y) in xs.iter().zip(ys.iter()) {
        for i in 0..d {
            let ri = row[i];
            b[i] += ri * y;
            for j in i..d {
                a[i][j] += ri * row[j];
            }
        }
    }
    #[allow(clippy::needless_range_loop)]
    for i in 0..d {
        for j in 0..i {
            a[i][j] = a[j][i];
        }
        // Do not penalize intercept (index 0)
        if i > 0 {
            a[i][i] += lambda;
        } else {
            a[i][i] += 1e-9;
        }
    }
    let w = solve_linear_system(&mut a, &mut b);
    let mut out = [0.0f64; 28];
    out.copy_from_slice(&w);
    out
}

fn fit_ridge_15(xs: &[[f64; 15]], ys: &[f64], lambda: f64) -> [f64; 15] {
    let d = 15;
    let mut a = vec![vec![0.0f64; d]; d];
    let mut b = vec![0.0f64; d];
    for (row, &y) in xs.iter().zip(ys.iter()) {
        for i in 0..d {
            let ri = row[i];
            b[i] += ri * y;
            for j in i..d {
                a[i][j] += ri * row[j];
            }
        }
    }
    #[allow(clippy::needless_range_loop)]
    for i in 0..d {
        for j in 0..i {
            a[i][j] = a[j][i];
        }
        if i > 0 {
            a[i][i] += lambda;
        } else {
            a[i][i] += 1e-9;
        }
    }
    let w = solve_linear_system(&mut a, &mut b);
    let mut out = [0.0f64; 15];
    out.copy_from_slice(&w);
    out
}

fn compute_mi_bits(counts: &[[u64; 8]; 8], total: u64) -> f64 {
    if total == 0 {
        return 0.0;
    }
    let tot = total as f64;
    let mut row_sum = [0u64; 8];
    let mut col_sum = [0u64; 8];
    for i in 0..8 {
        for j in 0..8 {
            row_sum[i] += counts[i][j];
            col_sum[j] += counts[i][j];
        }
    }
    let mut mi = 0.0f64;
    for i in 0..8 {
        for j in 0..8 {
            let c = counts[i][j];
            if c > 0 {
                let pxy = c as f64 / tot;
                let px = row_sum[i] as f64 / tot;
                let py = col_sum[j] as f64 / tot;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    mi
}

#[derive(Clone, Debug)]
pub struct DistinguisherSummary {
    pub id: String,
    pub label: String,
    pub n_real: u64,
    pub n_rand: u64,
    pub real_mean: f64,
    pub rand_mean: f64,
    pub auc: f64,
    pub pooled_z: f64,
    pub within_null_gate: bool,
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub mi_ddh_bits: f64,
    pub mi_rand_bits: f64,
    pub approx_cdh_r2: f64,
    pub max_distinguisher_abs_auc_dev: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub curves: Vec<Panel3CurveRow>,
    pub total_real_triples: u64,
    pub total_rand_triples: u64,
    pub distinguishers: Vec<DistinguisherSummary>,
    pub s3_qr_real_mean: f64,
    pub s3_qr_rand_mean: f64,
    pub s3_qr_auc: f64,
    pub s3_qr_z: f64,
    pub mean_mi_ddh_bits: f64,
    pub mean_mi_rand_bits: f64,
    pub pooled_approx_cdh_r2: f64,
    pub pooled_approx_cdh_msb_acc: f64,
    pub max_abs_pooled_z: f64,
    pub min_auc: f64,
    pub max_auc: f64,
    pub exceed_chance_count: u64,
}

struct TripleRec {
    xa: u64,
    ya: u64,
    xb: u64,
    yb: u64,
    xc: u64,
    yc: u64,
    pa: EcPoint,
    pb: EcPoint,
}

pub fn run_panel3(
    curve_bits: &[u32],
    n_real: u64,
    n_rand: u64,
    ridge_lambda: f64,
    rng_c: &mut SplitMix64,
    rng_t: &mut SplitMix64,
) -> Panel3Report {
    let n_curves = curve_bits.len();
    let tot_real = n_curves * n_real as usize;
    let tot_rand = n_curves * n_rand as usize;

    let mut d_real: [Vec<f64>; 8] = std::array::from_fn(|_| Vec::with_capacity(tot_real));
    let mut d_rand: [Vec<f64>; 8] = std::array::from_fn(|_| Vec::with_capacity(tot_rand));
    let mut s3_qr_real = Vec::with_capacity(tot_real);
    let mut s3_qr_rand = Vec::with_capacity(tot_rand);

    let mut mi_ddh_sum = 0.0f64;
    let mut mi_rand_sum = 0.0f64;

    // Pooled approx-CDH held-out predictions
    let mut cdh_y_true = Vec::with_capacity(tot_real / 2);
    let mut cdh_y_pred = Vec::with_capacity(tot_real / 2);
    let mut cdh_msb_hits = 0u64;
    let mut cdh_msb_total = 0u64;

    let mut curve_rows = Vec::with_capacity(n_curves);

    for &bits in curve_bits {
        let (curve, g, n) = sample_prime_order_curve(bits, rng_c);
        let p = curve.p;
        let pf = p as f64;
        let half_p = (p / 2) as f64;

        let mut gen_triple = |is_real: bool| -> TripleRec {
            let a = 1 + (rng_t.next_u64() % (n - 1));
            let b = 1 + (rng_t.next_u64() % (n - 1));
            let c = if is_real {
                ((a as u128 * b as u128) % n as u128) as u64
            } else {
                1 + (rng_t.next_u64() % (n - 1))
            };
            let pa = curve.scalar_mul(g, a);
            let pb = curve.scalar_mul(g, b);
            let pc = curve.scalar_mul(g, c);
            match (pa, pb, pc) {
                (EcPoint::Affine(xa, ya), EcPoint::Affine(xb, yb), EcPoint::Affine(xc, yc)) => {
                    TripleRec {
                        xa,
                        ya,
                        xb,
                        yb,
                        xc,
                        yc,
                        pa,
                        pb,
                    }
                }
                _ => panic!("nonzero scalar mod prime order produced Inf"),
            }
        };

        let mut reals = Vec::with_capacity(n_real as usize);
        let mut rands = Vec::with_capacity(n_rand as usize);
        for _ in 0..n_real {
            reals.push(gen_triple(true));
        }
        for _ in 0..n_rand {
            rands.push(gen_triple(false));
        }

        // Per-curve arrays for distinguishers 1..5 and 8
        let mut c_d_real: [Vec<f64>; 8] = std::array::from_fn(|_| Vec::with_capacity(n_real as usize));
        let mut c_d_rand: [Vec<f64>; 8] = std::array::from_fn(|_| Vec::with_capacity(n_rand as usize));

        // 8x8 MI full histograms + 50/50 train histograms for out-of-sample LLR
        let mut hist_ddh_all = [[0u64; 8]; 8];
        let mut hist_rand_all = [[0u64; 8]; 8];
        let mut hist_ddh_tr = [[0u64; 8]; 8];
        let mut hist_rand_tr = [[0u64; 8]; 8];

        let split_r = (n_real / 2) as usize;
        let split_u = (n_rand / 2) as usize;

        // Feature arrays for d7 (28 features) and approx-CDH (15 features)
        let mut x_tr_28 = Vec::with_capacity(split_r + split_u);
        let mut y_tr_28 = Vec::with_capacity(split_r + split_u);
        let mut x_tr_15 = Vec::with_capacity(split_r);
        let mut y_tr_15 = Vec::with_capacity(split_r);

        let bin8 = |v: u64| -> usize { ((v as u128 * 8) / p as u128).min(7) as usize };
        let norm_coord = |v: u64| -> f64 { 2.0 * (v as f64 / pf) - 1.0 };

        let mut process_batch = |triples: &[TripleRec],
                                 is_real: bool,
                                 split: usize,
                                 c_out: &mut [Vec<f64>; 8],
                                 g_out: &mut [Vec<f64>; 8],
                                 s3_qr_out: &mut Vec<f64>,
                                 hist_all: &mut [[u64; 8]; 8],
                                 hist_tr: &mut [[u64; 8]; 8]| {
            for (idx, tr) in triples.iter().enumerate() {
                // d1: normalized x-triple product
                let s1 = (tr.xa as f64 / pf) * (tr.xb as f64 / pf) * (tr.xc as f64 / pf);
                // d2: Legendre symbol product
                let s2 = (legendre(tr.xa, p) * legendre(tr.xb, p) * legendre(tr.xc, p)) as f64;
                // d3: Semaev S_3 normalized residue + QR indicator
                let s3_val = semaev_s3(&curve, tr.xa, tr.xb, tr.xc);
                let s3 = (s3_val as f64) / pf;
                let s3_qr = legendre(s3_val, p) as f64;
                // d4: proximity of x(C) to x(A+B) and x(A-B)
                let p_plus = curve.add(tr.pa, tr.pb);
                let p_minus = curve.add(tr.pa, curve.neg(tr.pb));
                let d_plus = match p_plus {
                    EcPoint::Affine(x, _) => (circ_dist(x, tr.xc, p) as f64) / half_p,
                    EcPoint::Inf => 1.0,
                };
                let d_minus = match p_minus {
                    EcPoint::Affine(x, _) => (circ_dist(x, tr.xc, p) as f64) / half_p,
                    EcPoint::Inf => 1.0,
                };
                let s4 = d_plus.min(d_minus);
                // d5: LSB XOR parity
                let s5 = ((tr.xa ^ tr.xb ^ tr.xc) & 1) as f64;
                // d8: 3-point secant determinant Legendre symbol
                let det = secant_det_mod(p, tr.xa, tr.ya, tr.xb, tr.yb, tr.xc, tr.yc);
                let s8 = legendre(det, p) as f64;

                c_out[0].push(s1);
                c_out[1].push(s2);
                c_out[2].push(s3);
                c_out[3].push(s4);
                c_out[4].push(s5);
                c_out[7].push(s8);

                g_out[0].push(s1);
                g_out[1].push(s2);
                g_out[2].push(s3);
                g_out[3].push(s4);
                g_out[4].push(s5);
                g_out[7].push(s8);
                s3_qr_out.push(s3_qr);

                // 8x8 MI bins: bin8((xA + xB) mod p) vs bin8(xC)
                let ba = bin8(mod_add(tr.xa, tr.xb, p));
                let bc = bin8(tr.xc);
                hist_all[ba][bc] += 1;
                if idx < split {
                    hist_tr[ba][bc] += 1;
                    let u6 = [
                        norm_coord(tr.xa),
                        norm_coord(tr.ya),
                        norm_coord(tr.xb),
                        norm_coord(tr.yb),
                        norm_coord(tr.xc),
                        norm_coord(tr.yc),
                    ];
                    x_tr_28.push(deg2_features(u6));
                    y_tr_28.push(if is_real { 1.0 } else { -1.0 });
                    if is_real {
                        x_tr_15.push(deg2_features_ab([u6[0], u6[1], u6[2], u6[3]]));
                        y_tr_15.push(tr.xc as f64 / pf);
                    }
                }
            }
        };

        process_batch(
            &reals,
            true,
            split_r,
            &mut c_d_real,
            &mut d_real,
            &mut s3_qr_real,
            &mut hist_ddh_all,
            &mut hist_ddh_tr,
        );
        process_batch(
            &rands,
            false,
            split_u,
            &mut c_d_rand,
            &mut d_rand,
            &mut s3_qr_rand,
            &mut hist_rand_all,
            &mut hist_rand_tr,
        );

        let mi_ddh = compute_mi_bits(&hist_ddh_all, n_real);
        let mi_rand = compute_mi_bits(&hist_rand_all, n_rand);
        mi_ddh_sum += mi_ddh;
        mi_rand_sum += mi_rand;

        // Fit out-of-sample degree-2 ridge classifier (d7) and approx-CDH regressor
        let w28 = fit_ridge_28(&x_tr_28, &y_tr_28, ridge_lambda);
        let w15 = fit_ridge_15(&x_tr_15, &y_tr_15, ridge_lambda);

        // Score held-out halves for d6 (MI LLR with Laplace smoothing) and d7 (ridge)
        let mut c_cdh_true = Vec::with_capacity(reals.len() - split_r);
        let mut c_cdh_pred = Vec::with_capacity(reals.len() - split_r);

        for tr in &reals[split_r..] {
            let ba = bin8(mod_add(tr.xa, tr.xb, p));
            let bc = bin8(tr.xc);
            let p_ddh = (hist_ddh_tr[ba][bc] as f64 + 1.0) / (split_r as f64 + 64.0);
            let p_rnd = (hist_rand_tr[ba][bc] as f64 + 1.0) / (split_u as f64 + 64.0);
            let llr = (p_ddh / p_rnd).ln();
            c_d_real[5].push(llr);
            d_real[5].push(llr);

            let u6 = [
                norm_coord(tr.xa),
                norm_coord(tr.ya),
                norm_coord(tr.xb),
                norm_coord(tr.yb),
                norm_coord(tr.xc),
                norm_coord(tr.yc),
            ];
            let f28 = deg2_features(u6);
            let score: f64 = f28.iter().zip(w28.iter()).map(|(a, b)| a * b).sum();
            c_d_real[6].push(score);
            d_real[6].push(score);

            let f15 = deg2_features_ab([u6[0], u6[1], u6[2], u6[3]]);
            let pred_xc: f64 = f15.iter().zip(w15.iter()).map(|(a, b)| a * b).sum();
            let true_xc = tr.xc as f64 / pf;
            c_cdh_true.push(true_xc);
            c_cdh_pred.push(pred_xc);
            cdh_y_true.push(true_xc);
            cdh_y_pred.push(pred_xc);
            if (pred_xc >= 0.5) == (true_xc >= 0.5) {
                cdh_msb_hits += 1;
            }
            cdh_msb_total += 1;
        }
        for tr in &rands[split_u..] {
            let ba = bin8(mod_add(tr.xa, tr.xb, p));
            let bc = bin8(tr.xc);
            let p_ddh = (hist_ddh_tr[ba][bc] as f64 + 1.0) / (split_r as f64 + 64.0);
            let p_rnd = (hist_rand_tr[ba][bc] as f64 + 1.0) / (split_u as f64 + 64.0);
            let llr = (p_ddh / p_rnd).ln();
            c_d_rand[5].push(llr);
            d_rand[5].push(llr);

            let u6 = [
                norm_coord(tr.xa),
                norm_coord(tr.ya),
                norm_coord(tr.xb),
                norm_coord(tr.yb),
                norm_coord(tr.xc),
                norm_coord(tr.yc),
            ];
            let f28 = deg2_features(u6);
            let score: f64 = f28.iter().zip(w28.iter()).map(|(a, b)| a * b).sum();
            c_d_rand[6].push(score);
            d_rand[6].push(score);
        }

        let mut max_dev = 0.0f64;
        for k in 0..8 {
            let auc = roc_auc(&c_d_real[k], &c_d_rand[k]);
            max_dev = max_dev.max((auc - 0.5).abs());
        }
        let c_r2 = compute_r2(&c_cdh_true, &c_cdh_pred);
        curve_rows.push(Panel3CurveRow {
            bits,
            p,
            order_n: n,
            mi_ddh_bits: mi_ddh,
            mi_rand_bits: mi_rand,
            approx_cdh_r2: c_r2,
            max_distinguisher_abs_auc_dev: max_dev,
        });
    }

    let meta = [
        ("d1_norm_x_prod", "Normalized x(A)*x(B)*x(C)/p^3"),
        ("d2_legendre_prod", "Legendre product (xA|p)(xB|p)(xC|p)"),
        ("d3_semaev_s3_stat", "Semaev S_3(xA,xB,xC)/p residue"),
        ("d4_add_sub_prox", "Circular proximity to x(A+-B)"),
        ("d5_lsb_xor_parity", "LSB(xA) ^ LSB(xB) ^ LSB(xC) parity"),
        ("d6_mi_8x8", "8x8 MI out-of-sample LLR"),
        ("d7_deg2_ridge", "Degree-<=2 out-of-sample ridge"),
        ("d8_secant_det_leg", "3-pt secant det Legendre symbol"),
    ];

    let mut summaries = Vec::with_capacity(8);
    let mut max_abs_z = 0.0f64;
    let mut min_auc = 1.0f64;
    let mut max_auc = 0.0f64;
    let mut exceed = 0u64;

    for (idx, &(id, label)) in meta.iter().enumerate() {
        let r = &d_real[idx];
        let u = &d_rand[idx];
        let rm = r.iter().sum::<f64>() / r.len() as f64;
        let um = u.iter().sum::<f64>() / u.len() as f64;
        let auc = roc_auc(r, u);
        let z = welch_z(r, u);
        let ok = (0.49..=0.51).contains(&auc) && z.abs() < 2.0;
        if !ok {
            exceed += 1;
        }
        max_abs_z = max_abs_z.max(z.abs());
        min_auc = min_auc.min(auc);
        max_auc = max_auc.max(auc);
        summaries.push(DistinguisherSummary {
            id: id.to_string(),
            label: label.to_string(),
            n_real: r.len() as u64,
            n_rand: u.len() as u64,
            real_mean: rm,
            rand_mean: um,
            auc,
            pooled_z: z,
            within_null_gate: ok,
        });
    }

    let s3_qr_rm = s3_qr_real.iter().sum::<f64>() / s3_qr_real.len() as f64;
    let s3_qr_um = s3_qr_rand.iter().sum::<f64>() / s3_qr_rand.len() as f64;
    let s3_qr_auc = roc_auc(&s3_qr_real, &s3_qr_rand);
    let s3_qr_z = welch_z(&s3_qr_real, &s3_qr_rand);

    Panel3Report {
        curves: curve_rows,
        total_real_triples: tot_real as u64,
        total_rand_triples: tot_rand as u64,
        distinguishers: summaries,
        s3_qr_real_mean: s3_qr_rm,
        s3_qr_rand_mean: s3_qr_um,
        s3_qr_auc,
        s3_qr_z,
        mean_mi_ddh_bits: mi_ddh_sum / n_curves as f64,
        mean_mi_rand_bits: mi_rand_sum / n_curves as f64,
        pooled_approx_cdh_r2: compute_r2(&cdh_y_true, &cdh_y_pred),
        pooled_approx_cdh_msb_acc: cdh_msb_hits as f64 / cdh_msb_total as f64,
        max_abs_pooled_z: max_abs_z,
        min_auc,
        max_auc,
        exceed_chance_count: exceed,
    }
}

fn compute_r2(y_true: &[f64], y_pred: &[f64]) -> f64 {
    let n = y_true.len() as f64;
    let mean = y_true.iter().sum::<f64>() / n;
    let ss_tot: f64 = y_true.iter().map(|&y| (y - mean).powi(2)).sum();
    let ss_res: f64 = y_true
        .iter()
        .zip(y_pred.iter())
        .map(|(&y, &yp)| (y - yp).powi(2))
        .sum();
    if ss_tot <= 0.0 {
        0.0
    } else {
        1.0 - ss_res / ss_tot
    }
}
