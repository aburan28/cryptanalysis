#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::ec::{Curve, Point, Rng};
use crate::ml::{extract_features, FEAT_DIM};

pub const LATENT_DIM: usize = 4;

#[derive(Clone, Debug)]
pub struct LatentMetrics {
    pub train_r2_add: f64,
    pub test_r2_add: f64,
    pub test_r2_corr: f64,
    pub test_output_std: f64,
}

pub struct PairDataset {
    pub f_a: Vec<[f64; FEAT_DIM]>,
    pub f_b: Vec<[f64; FEAT_DIM]>,
    pub f_ab: Vec<[f64; FEAT_DIM]>,
}

/// Build additive-pair dataset (A, B, A+B) under one of four regimes:
/// 0: planted_additive_control (linear additive coordinates on non-wrapping [1, N/4))
/// 1: planted_torus_control (character embedding (cos, sin) on Z/NZ)
/// 2: genuine_prime_order (authentic affine coordinates on E(F_p))
/// 3: scrambled_group_null (bijective cryptographic relabelling destroying affine coordinates)
pub fn build_pair_dataset(
    curve: &Curve,
    n_pairs: usize,
    regime: usize,
    pool: &[u64],
    scramble_seed: u64,
    rng: &mut Rng,
) -> PairDataset {
    let p = curve.p;
    let n = curve.order;
    let mut scramble_map: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut sc_rng = Rng::new(scramble_seed);

    let mut feat_for_k = |k: u64| -> [f64; FEAT_DIM] {
        let km = k % n;
        match regime {
            0 => {
                // Planted additive group control: x_k = k, y_k = (7*k + 13) mod p (non-wrapping for k < p/4)
                let x = km % p;
                let y = (7 * km + 13) % p;
                extract_features(x, y, p, curve.bits)
            }
            1 => {
                // Planted torus character embedding (exact 2D rotation linearization)
                let theta = 2.0 * std::f64::consts::PI * (km as f64) / (n as f64);
                let mut f = [0.0f64; FEAT_DIM];
                f[0] = theta.cos();
                f[1] = theta.sin();
                f[2] = (2.0 * theta).cos();
                f[3] = (2.0 * theta).sin();
                f
            }
            2 => {
                // Genuine prime-order E(F_p)
                match curve.scalar_mul(km, curve.gen) {
                    Point::Affine(x, y) => extract_features(x, y, p, curve.bits),
                    Point::Inf => [0.0f64; FEAT_DIM],
                }
            }
            3 => {
                // Scrambled group null: bijective deterministic relabelling k -> random (x', y') in F_p^2
                let (rx, ry) = *scramble_map.entry(km).or_insert_with(|| {
                    let mut h = Rng::new(scramble_seed ^ km.wrapping_mul(0xD1B5_4A32_D192_ED03));
                    let _ = sc_rng.next_u64();
                    (h.gen_range(p), h.gen_range(p))
                });
                extract_features(rx, ry, p, curve.bits)
            }
            _ => unreachable!(),
        }
    };

    let mut f_a = Vec::with_capacity(n_pairs);
    let mut f_b = Vec::with_capacity(n_pairs);
    let mut f_ab = Vec::with_capacity(n_pairs);
    let plen = pool.len() as u64;

    for _ in 0..n_pairs {
        let a = pool[rng.gen_range(plen) as usize];
        let b = pool[rng.gen_range(plen) as usize];
        let ab = (a + b) % n;
        f_a.push(feat_for_k(a));
        f_b.push(feat_for_k(b));
        f_ab.push(feat_for_k(ab));
    }
    PairDataset { f_a, f_b, f_ab }
}

/// Evaluate additivity R^2_add, best linear predictability R^2_corr (between phi(A+B) and phi(A)+phi(B)),
/// and average per-coordinate output std.
fn compute_additivity_metrics(
    za: &[[f64; LATENT_DIM]],
    zb: &[[f64; LATENT_DIM]],
    zab: &[[f64; LATENT_DIM]],
) -> (f64, f64, f64) {
    let n = za.len() as f64;
    let mut mean_ab = [0.0f64; LATENT_DIM];
    let mut mean_sum = [0.0f64; LATENT_DIM];
    for i in 0..za.len() {
        for d in 0..LATENT_DIM {
            mean_ab[d] += zab[i][d];
            mean_sum[d] += za[i][d] + zb[i][d];
        }
    }
    for d in 0..LATENT_DIM {
        mean_ab[d] /= n;
        mean_sum[d] /= n;
    }

    let mut mse = 0.0f64;
    let mut var_ab = 0.0f64;
    let mut corr_r2_sum = 0.0f64;
    let mut active_dims = 0usize;

    for d in 0..LATENT_DIM {
        let mut vd_ab = 0.0f64;
        let mut vd_sum = 0.0f64;
        let mut cov = 0.0f64;
        for i in 0..za.len() {
            let s = za[i][d] + zb[i][d];
            let err = zab[i][d] - s;
            mse += err * err;
            let da = zab[i][d] - mean_ab[d];
            let ds = s - mean_sum[d];
            vd_ab += da * da;
            vd_sum += ds * ds;
            cov += da * ds;
        }
        var_ab += vd_ab;
        if vd_ab > 1e-12 && vd_sum > 1e-12 {
            let r = cov / (vd_ab * vd_sum).sqrt();
            corr_r2_sum += r * r;
            active_dims += 1;
        }
    }

    let output_std = (var_ab / (n * (LATENT_DIM as f64))).sqrt();
    let r2_add = if var_ab > 1e-12 { 1.0 - mse / var_ab } else { 0.0 };
    let r2_corr = if active_dims > 0 {
        corr_r2_sum / (active_dims as f64)
    } else {
        0.0
    };
    (r2_add, r2_corr, output_std)
}

/// Evaluate exact 2D torus rotation linearization (cos(a+b) = cos a cos b - sin a sin b, sin(a+b) = sin a cos b + cos a sin b).
pub fn eval_torus_rotation_control(train: &PairDataset, test: &PairDataset) -> LatentMetrics {
    // Fit linear map from [cos a cos b, sin a sin b, sin a cos b, cos a sin b] -> [cos(a+b), sin(a+b)]
    // via 4x4 ridge regression (closed-form), testing exact bilinear rotation recovery.
    let fit_dim = 4usize;
    let mut ata = vec![vec![0.0f64; fit_dim]; fit_dim];
    let mut aty = vec![[0.0f64; 2]; fit_dim];
    let make_phi = |a: &[f64; FEAT_DIM], b: &[f64; FEAT_DIM]| -> [f64; 4] {
        [a[0] * b[0], a[1] * b[1], a[1] * b[0], a[0] * b[1]]
    };
    for i in 0..train.f_a.len() {
        let p = make_phi(&train.f_a[i], &train.f_b[i]);
        let y0 = train.f_ab[i][0];
        let y1 = train.f_ab[i][1];
        for r in 0..fit_dim {
            aty[r][0] += p[r] * y0;
            aty[r][1] += p[r] * y1;
            for c in 0..fit_dim {
                ata[r][c] += p[r] * p[c];
            }
        }
    }
    for (r, row) in ata.iter_mut().enumerate().take(fit_dim) {
        row[r] += 1e-6;
    }
    let b0: Vec<f64> = (0..fit_dim).map(|r| aty[r][0]).collect();
    let b1: Vec<f64> = (0..fit_dim).map(|r| aty[r][1]).collect();
    let w0 = crate::ml::cholesky_solve(&ata, &b0);
    let w1 = crate::ml::cholesky_solve(&ata, &b1);

    let eval_ds = |ds: &PairDataset| -> (f64, f64, f64) {
        let mut mse = 0.0f64;
        let mut var = 0.0f64;
        let n = ds.f_a.len() as f64;
        let mut m0 = 0.0f64;
        let mut m1 = 0.0f64;
        for i in 0..ds.f_a.len() {
            m0 += ds.f_ab[i][0];
            m1 += ds.f_ab[i][1];
        }
        m0 /= n;
        m1 /= n;
        for i in 0..ds.f_a.len() {
            let p = make_phi(&ds.f_a[i], &ds.f_b[i]);
            let pred0: f64 = (0..fit_dim).map(|r| w0[r] * p[r]).sum();
            let pred1: f64 = (0..fit_dim).map(|r| w1[r] * p[r]).sum();
            let e0 = ds.f_ab[i][0] - pred0;
            let e1 = ds.f_ab[i][1] - pred1;
            mse += e0 * e0 + e1 * e1;
            let d0 = ds.f_ab[i][0] - m0;
            let d1 = ds.f_ab[i][1] - m1;
            var += d0 * d0 + d1 * d1;
        }
        let r2 = if var > 1e-12 { 1.0 - mse / var } else { 0.0 };
        let std = (var / (2.0 * n)).sqrt();
        (r2, r2.clamp(0.0, 1.0), std)
    };

    let (tr_r2, _, _) = eval_ds(train);
    let (te_r2, te_corr, te_std) = eval_ds(test);
    LatentMetrics {
        train_r2_add: tr_r2,
        test_r2_add: te_r2,
        test_r2_corr: te_corr,
        test_output_std: te_std,
    }
}

/// Jacobi symmetric eigendecomposition for small d x d matrices (zero external dependencies).
/// Returns (eigenvalues, eigenvectors_columns).
pub fn jacobi_eigen(mut a: Vec<Vec<f64>>) -> (Vec<f64>, Vec<Vec<f64>>) {
    let d = a.len();
    let mut v = vec![vec![0.0f64; d]; d];
    for (i, row) in v.iter_mut().enumerate().take(d) {
        row[i] = 1.0;
    }
    for _sweep in 0..40 {
        let mut max_off = 0.0f64;
        for p in 0..d {
            for q in (p + 1)..d {
                let apq = a[p][q];
                if apq.abs() > max_off {
                    max_off = apq.abs();
                }
                if apq.abs() < 1e-13 {
                    continue;
                }
                let app = a[p][p];
                let aqq = a[q][q];
                let tau = (aqq - app) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;

                a[p][p] = app - t * apq;
                a[q][q] = aqq + t * apq;
                a[p][q] = 0.0;
                a[q][p] = 0.0;
                let mut r = 0usize;
                while r < d {
                    if r != p && r != q {
                        let arp = a[r][p];
                        let arq = a[r][q];
                        let nrp = c * arp - s * arq;
                        let nrq = s * arp + c * arq;
                        a[r][p] = nrp;
                        a[p][r] = nrp;
                        a[r][q] = nrq;
                        a[q][r] = nrq;
                    }
                    r += 1;
                }
                for row in v.iter_mut().take(d) {
                    let vrp = row[p];
                    let vrq = row[q];
                    row[p] = c * vrp - s * vrq;
                    row[q] = s * vrp + c * vrq;
                }
            }
        }
        if max_off < 1e-12 {
            break;
        }
    }
    let evals = (0..d).map(|i| a[i][i]).collect();
    (evals, v)
}

/// Encoder (3): Exact closed-form spectral/ridge linear encoder minimizing
/// E[||W(f(A+B) - f(A) - f(B))||^2] subject to W (Cov(f) + ridge*I) W^T = I_d.
pub fn fit_eval_ridge_spectral(
    train: &PairDataset,
    test: &PairDataset,
    ridge_reg: f64,
) -> LatentMetrics {
    let n = train.f_a.len() as f64;

    // Identify non-degenerate active features (training std > 1e-6) and scale by origin-preserving 1/rms
    // so zero-variance features cannot create spurious zero generalized eigenvalues.
    let mut mean_f = [0.0f64; FEAT_DIM];
    let mut rms_f = [0.0f64; FEAT_DIM];
    for row in &train.f_ab {
        for j in 0..FEAT_DIM {
            mean_f[j] += row[j];
            rms_f[j] += row[j] * row[j];
        }
    }
    for j in 0..FEAT_DIM {
        mean_f[j] /= n;
        rms_f[j] = (rms_f[j] / n).sqrt();
    }
    let mut active_cols = Vec::with_capacity(FEAT_DIM);
    for j in 0..FEAT_DIM {
        let mut v = 0.0f64;
        for row in &train.f_ab {
            let d = row[j] - mean_f[j];
            v += d * d;
        }
        if (v / n).sqrt() > 1e-6 && rms_f[j] > 1e-6 {
            active_cols.push(j);
        }
    }
    let da = active_cols.len();
    if da == 0 {
        return LatentMetrics {
            train_r2_add: 0.0,
            test_r2_add: 0.0,
            test_r2_corr: 0.0,
            test_output_std: 0.0,
        };
    }

    let mut cov = vec![vec![0.0f64; da]; da];
    let mut add_mat = vec![vec![0.0f64; da]; da];

    for i in 0..train.f_a.len() {
        let mut diff = vec![0.0f64; da];
        let mut cent = vec![0.0f64; da];
        for (a_idx, &j) in active_cols.iter().enumerate() {
            let inv_r = 1.0 / rms_f[j];
            diff[a_idx] = (train.f_ab[i][j] - train.f_a[i][j] - train.f_b[i][j]) * inv_r;
            cent[a_idx] = (train.f_ab[i][j] - mean_f[j]) * inv_r;
        }
        for r in 0..da {
            for c in r..da {
                cov[r][c] += cent[r] * cent[c];
                add_mat[r][c] += diff[r] * diff[c];
            }
        }
    }
    for r in 0..da {
        for c in r..da {
            cov[r][c] /= n;
            cov[c][r] = cov[r][c];
            add_mat[r][c] /= n;
            add_mat[c][r] = add_mat[r][c];
        }
        cov[r][r] += ridge_reg;
    }

    // Compute B^{-1/2} via eigendecomposition of cov
    let (b_vals, b_vecs) = jacobi_eigen(cov);
    let mut b_inv_sqrt = vec![vec![0.0f64; da]; da];
    for i in 0..da {
        for j in 0..da {
            let mut s = 0.0f64;
            for k in 0..da {
                let lam = b_vals[k].max(ridge_reg);
                s += b_vecs[i][k] * b_vecs[j][k] / lam.sqrt();
            }
            b_inv_sqrt[i][j] = s;
        }
    }

    // M = B^{-1/2} A B^{-1/2}
    let mut tmp = vec![vec![0.0f64; da]; da];
    for i in 0..da {
        for j in 0..da {
            let mut s = 0.0f64;
            for k in 0..da {
                s += b_inv_sqrt[i][k] * add_mat[k][j];
            }
            tmp[i][j] = s;
        }
    }
    let mut m_mat = vec![vec![0.0f64; da]; da];
    for i in 0..da {
        for j in 0..da {
            let mut s = 0.0f64;
            for k in 0..da {
                s += tmp[i][k] * b_inv_sqrt[k][j];
            }
            m_mat[i][j] = s;
        }
    }
    let mut i = 0usize;
    while i < da {
        let mut j = i + 1;
        while j < da {
            let avg = 0.5 * (m_mat[i][j] + m_mat[j][i]);
            m_mat[i][j] = avg;
            m_mat[j][i] = avg;
            j += 1;
        }
        i += 1;
    }

    let (m_vals, m_vecs) = jacobi_eigen(m_mat);
    let mut order: Vec<usize> = (0..da).collect();
    order.sort_by(|&a, &b| m_vals[a].total_cmp(&m_vals[b]));

    let best_col = order[0];
    let mut w0 = [0.0f64; FEAT_DIM];
    for (a_idx, &j) in active_cols.iter().enumerate() {
        let mut s = 0.0f64;
        for k in 0..da {
            s += b_inv_sqrt[a_idx][k] * m_vecs[k][best_col];
        }
        w0[j] = s / rms_f[j];
    }

    let project_best = |xs: &[[f64; FEAT_DIM]]| -> Vec<[f64; LATENT_DIM]> {
        xs.iter()
            .map(|row| {
                let mut val = 0.0f64;
                for j in 0..FEAT_DIM {
                    val += w0[j] * row[j];
                }
                [val; LATENT_DIM]
            })
            .collect()
    };

    let (tr_r2, _, _) = compute_additivity_metrics(
        &project_best(&train.f_a),
        &project_best(&train.f_b),
        &project_best(&train.f_ab),
    );
    let (te_r2, te_corr, te_std) = compute_additivity_metrics(
        &project_best(&test.f_a),
        &project_best(&test.f_b),
        &project_best(&test.f_ab),
    );

    LatentMetrics {
        train_r2_add: tr_r2,
        test_r2_add: te_r2,
        test_r2_corr: te_corr,
        test_output_std: te_std,
    }
}

#[derive(Clone, Copy, Debug)]
pub struct MlpEncoderCfg {
    pub hidden: usize,
    pub epochs: usize,
    pub lr_max: f64,
    pub lr_min: f64,
    pub var_reg_weight: f64,
}

/// Encoders (1) & (2): 2-layer FP64 MLP encoder `32 -> H=32 (ReLU) -> 4`
/// minimizing `||phi(A+B) - phi(A) - phi(B)||^2` (either unpenalized or variance-normalized).
pub fn fit_eval_mlp_encoder(
    train: &PairDataset,
    test: &PairDataset,
    cfg: MlpEncoderCfg,
    rng: &mut Rng,
) -> LatentMetrics {
    let hidden = cfg.hidden;
    let epochs = cfg.epochs;
    let lr_max = cfg.lr_max;
    let lr_min = cfg.lr_min;
    let var_reg_weight = cfg.var_reg_weight;
    let scale1 = (2.0 / (FEAT_DIM as f64)).sqrt();
    let scale2 = (1.0 / (hidden as f64)).sqrt();

    // Origin-preserving RMS feature scaling (preserves exact additivity f(A+B)=f(A)+f(B) while normalizing feature scale).
    let mut rms = [0.0f64; FEAT_DIM];
    let n_tr_f = train.f_ab.len() as f64;
    for row in &train.f_ab {
        for j in 0..FEAT_DIM {
            rms[j] += row[j] * row[j];
        }
    }
    let mut inv_rms = [1.0f64; FEAT_DIM];
    for j in 0..FEAT_DIM {
        let r = (rms[j] / n_tr_f).sqrt();
        inv_rms[j] = if r > 1e-9 { 1.0 / r } else { 0.0 };
    }
    let scale_rows = |rows: &[[f64; FEAT_DIM]]| -> Vec<[f64; FEAT_DIM]> {
        rows.iter()
            .map(|r| {
                let mut o = [0.0f64; FEAT_DIM];
                for j in 0..FEAT_DIM {
                    o[j] = r[j] * inv_rms[j];
                }
                o
            })
            .collect()
    };
    let tr_a = scale_rows(&train.f_a);
    let tr_b = scale_rows(&train.f_b);
    let tr_ab = scale_rows(&train.f_ab);
    let te_a = scale_rows(&test.f_a);
    let te_b = scale_rows(&test.f_b);
    let te_ab = scale_rows(&test.f_ab);

    assert_eq!(hidden, 32);
    let mut w1 = vec![[0.0f64; FEAT_DIM]; 32];
    let mut b1 = vec![0.0f64; 32];
    let mut w2_arr = [[0.0f64; 32]; LATENT_DIM];
    let mut b2 = [0.0f64; LATENT_DIM];
    for h in 0..32 {
        for w in &mut w1[h] {
            *w = rng.next_normal() * scale1;
        }
        for row in &mut w2_arr {
            row[h] = rng.next_normal() * scale2;
        }
    }

    let forward_one = |row: &[f64; FEAT_DIM],
                       w1: &[[f64; FEAT_DIM]],
                       b1: &[f64],
                       w2: &[[f64; 32]],
                       b2: &[f64; LATENT_DIM]|
     -> ([f64; 32], [f64; LATENT_DIM]) {
        let mut act = [0.0f64; 32];
        for h in 0..hidden {
            let mut pre = b1[h];
            for j in 0..FEAT_DIM {
                pre += w1[h][j] * row[j];
            }
            act[h] = if pre > 0.0 { pre } else { 0.0 };
        }
        let mut out = *b2;
        for d in 0..LATENT_DIM {
            for h in 0..hidden {
                out[d] += w2[d][h] * act[h];
            }
        }
        (act, out)
    };

    let n = train.f_a.len();
    let batch_size = 32usize;
    let beta1 = 0.9f64;
    let beta2 = 0.999f64;
    let eps = 1e-8f64;
    let wd = 1.5e-2f64;
    let mut mw1 = vec![[0.0f64; FEAT_DIM]; 32];
    let mut vw1 = vec![[0.0f64; FEAT_DIM]; 32];
    let mut mb1 = [0.0f64; 32];
    let mut vb1 = [0.0f64; 32];
    let mut mw2 = [[0.0f64; 32]; LATENT_DIM];
    let mut vw2 = [[0.0f64; 32]; LATENT_DIM];
    let mut mb2 = [0.0f64; LATENT_DIM];
    let mut vb2 = [0.0f64; LATENT_DIM];
    let mut step_t = 0i32;
    let mut order: Vec<usize> = (0..n).collect();

    for ep in 0..epochs {
        rng.shuffle(&mut order);
        let frac = (ep as f64) / (epochs.max(1) as f64);
        let lr = lr_min + 0.5 * (lr_max - lr_min) * (1.0 + (std::f64::consts::PI * frac).cos());
        let mut start = 0usize;
        while start < n {
            let end = (start + batch_size).min(n);
            let bs = end - start;
            let bsf = bs as f64;

            let mut acts_a = Vec::with_capacity(bs);
            let mut acts_b = Vec::with_capacity(bs);
            let mut acts_ab = Vec::with_capacity(bs);
            let mut z_a = Vec::with_capacity(bs);
            let mut z_b = Vec::with_capacity(bs);
            let mut z_ab = Vec::with_capacity(bs);

            for &idx in &order[start..end] {
                let (aa, za) = forward_one(&tr_a[idx], &w1, &b1, &w2_arr, &b2);
                let (ab, zb) = forward_one(&tr_b[idx], &w1, &b1, &w2_arr, &b2);
                let (aab, zab) = forward_one(&tr_ab[idx], &w1, &b1, &w2_arr, &b2);
                acts_a.push(aa);
                acts_b.push(ab);
                acts_ab.push(aab);
                z_a.push(za);
                z_b.push(zb);
                z_ab.push(zab);
            }

            // Compute batch mean & variance of z_ab for variance regularization
            let mut mean_z = [0.0f64; LATENT_DIM];
            let mut var_z = [0.0f64; LATENT_DIM];
            if var_reg_weight > 0.0 {
                for z in &z_ab {
                    for d in 0..LATENT_DIM {
                        mean_z[d] += z[d];
                    }
                }
                for m in &mut mean_z {
                    *m /= bsf;
                }
                for z in &z_ab {
                    for d in 0..LATENT_DIM {
                        let diff = z[d] - mean_z[d];
                        var_z[d] += diff * diff;
                    }
                }
                for v in &mut var_z {
                    *v /= bsf;
                }
            }

            let mut gw1 = vec![[0.0f64; FEAT_DIM]; 32];
            let mut gb1 = [0.0f64; 32];
            let mut gw2 = [[0.0f64; 32]; LATENT_DIM];
            let mut gb2 = [0.0f64; LATENT_DIM];

            let mut backprop_one = |row: &[f64; FEAT_DIM], act: &[f64; 32], dz: &[f64; LATENT_DIM]| {
                for d in 0..LATENT_DIM {
                    gb2[d] += dz[d];
                    for h in 0..32 {
                        gw2[d][h] += dz[d] * act[h];
                    }
                }
                for h in 0..32 {
                    if act[h] > 0.0 {
                        let mut dh = 0.0f64;
                        for d in 0..LATENT_DIM {
                            dh += dz[d] * w2_arr[d][h];
                        }
                        gb1[h] += dh;
                        for j in 0..FEAT_DIM {
                            gw1[h][j] += dh * row[j];
                        }
                    }
                }
            };

            for (bi, &idx) in order[start..end].iter().enumerate() {
                let mut err = [0.0f64; LATENT_DIM];
                for d in 0..LATENT_DIM {
                    err[d] = (z_ab[bi][d] - z_a[bi][d] - z_b[bi][d]) * (2.0 / bsf);
                }
                let mut dz_ab = err;
                let mut dz_a = [0.0f64; LATENT_DIM];
                let mut dz_b = [0.0f64; LATENT_DIM];
                for d in 0..LATENT_DIM {
                    dz_a[d] = -err[d];
                    dz_b[d] = -err[d];
                }
                if var_reg_weight > 0.0 {
                    // VICReg std penalty: (std_z - 1.0)^2 -> dL/dz_ab = 2 * (std_z - 1) / std_z * (z - mean) / bs
                    for d in 0..LATENT_DIM {
                        let sd = (var_z[d] + 1e-6).sqrt();
                        let vgrad = var_reg_weight * 2.0 * (sd - 1.0) * (z_ab[bi][d] - mean_z[d]) / (bsf * sd);
                        dz_ab[d] += vgrad;
                    }
                }
                backprop_one(&tr_a[idx], &acts_a[bi], &dz_a);
                backprop_one(&tr_b[idx], &acts_b[bi], &dz_b);
                backprop_one(&tr_ab[idx], &acts_ab[bi], &dz_ab);
            }

            // AdamW update with bias correction and gradient clipping
            step_t += 1;
            let bc1 = 1.0 - beta1.powi(step_t);
            let bc2 = 1.0 - beta2.powi(step_t);
            let step_lr = lr * 0.4;
            let adam_step = |param: &mut f64, m: &mut f64, v: &mut f64, g_raw: f64, decay: f64| {
                let g = g_raw.clamp(-5.0, 5.0);
                *m = beta1 * (*m) + (1.0 - beta1) * g;
                *v = beta2 * (*v) + (1.0 - beta2) * g * g;
                let mh = *m / bc1;
                let vh = *v / bc2;
                *param -= step_lr * (mh / (vh.sqrt() + eps) + decay * (*param));
            };
            for d in 0..LATENT_DIM {
                adam_step(&mut b2[d], &mut mb2[d], &mut vb2[d], gb2[d], wd);
                for h in 0..32 {
                    adam_step(&mut w2_arr[d][h], &mut mw2[d][h], &mut vw2[d][h], gw2[d][h], wd);
                }
            }
            for h in 0..32 {
                adam_step(&mut b1[h], &mut mb1[h], &mut vb1[h], gb1[h], wd);
                for j in 0..FEAT_DIM {
                    adam_step(&mut w1[h][j], &mut mw1[h][j], &mut vw1[h][j], gw1[h][j], wd);
                }
            }

            start = end;
        }
    }

    let eval_scaled = |sa: &[[f64; FEAT_DIM]], sb: &[[f64; FEAT_DIM]], sab: &[[f64; FEAT_DIM]]| -> (f64, f64, f64) {
        let mut za = Vec::with_capacity(sa.len());
        let mut zb = Vec::with_capacity(sb.len());
        let mut zab = Vec::with_capacity(sab.len());
        for i in 0..sa.len() {
            za.push(forward_one(&sa[i], &w1, &b1, &w2_arr, &b2).1);
            zb.push(forward_one(&sb[i], &w1, &b1, &w2_arr, &b2).1);
            zab.push(forward_one(&sab[i], &w1, &b1, &w2_arr, &b2).1);
        }
        compute_additivity_metrics(&za, &zb, &zab)
    };

    let (tr_r2, _, _) = eval_scaled(&tr_a, &tr_b, &tr_ab);
    let (te_r2, te_corr, te_std) = eval_scaled(&te_a, &te_b, &te_ab);
    LatentMetrics {
        train_r2_add: tr_r2,
        test_r2_add: te_r2,
        test_r2_corr: te_corr,
        test_output_std: te_std,
    }
}
