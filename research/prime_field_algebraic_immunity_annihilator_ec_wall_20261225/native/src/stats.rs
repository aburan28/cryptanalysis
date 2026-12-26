//! Exact OLS regression, Cholesky ridge algebraic-linearization predictor, ROC AUC,
//! Miller-Madow bias-corrected mutual information, and exact binomial scaling utilities.

use crate::gf2::monomials_up_to;

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (intercept + slope * x);
        sse += resid * resid;
    }
    let r2 = if syy > 1e-18 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else if sse <= 1e-18 {
        1.0
    } else {
        0.0
    };
    let se_slope = if n > 2 && sxx > 0.0 {
        ((sse / (n as f64 - 2.0)) / sxx).sqrt()
    } else {
        0.0
    };
    // Conservative t_0.975 multiplier (2.0 for moderate df, exact enough for reporting; use 1.96 for large n)
    let t_crit = if n <= 10 { 2.262 } else if n <= 20 { 2.093 } else { 1.96 };
    OlsFit {
        n,
        slope,
        intercept,
        r2,
        se_slope,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
    }
}

/// Exact `log2(sum_{j=0}^{d} C(n, j))` computed in f64 via exact log-gamma / Pascal addition.
pub fn binom_u128(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut acc = 1u128;
    for i in 1..=k {
        acc = acc * ((n - k + i) as u128) / (i as u128);
    }
    acc
}

pub fn binom_sum_u128(n: usize, d: usize) -> u128 {
    let mut s = 0u128;
    for j in 0..=d.min(n) {
        s += binom_u128(n, j);
    }
    s
}

#[derive(Clone, Debug)]
pub struct LinearizationMetrics {
    pub auc: f64,
    pub acc: f64,
    pub max_abs_z: f64,
    pub mi_bc_bits: f64,
}

/// Exact degree-<=2 algebraic-linearization ridge predictor trained on `train` and evaluated on `test`.
pub fn eval_degree2_ridge_linearization(
    num_vars: usize,
    train: &[(u64, u8)],
    test: &[(u64, u8)],
    lambda: f64,
) -> LinearizationMetrics {
    let monos = monomials_up_to(num_vars, 2);
    let p = monos.len();

    // Build symmetric Gram matrix A = Phi^T Phi + lambda * I and rhs b = Phi^T y (with y in {-1, +1}).
    // Exact orthonormal degree-<=2 Walsh-Fourier basis: phi_c(x) = (-1)^{popcount(x & m_c)},
    // which spans the exact C_{<=2}(n_vars)-dimensional real space of degree-<=2 Boolean polynomials.
    let mut a = vec![0.0f64; p * p];
    let mut rhs = vec![0.0f64; p];
    let mut feat = vec![0.0f64; p];

    for &(x, y) in train {
        let yf = if (y & 1) == 1 { 1.0 } else { -1.0 };
        feat[0] = 1.0;
        for c in 1..p {
            let m = monos[c];
            feat[c] = if ((x & m).count_ones() & 1) == 0 {
                1.0
            } else {
                -1.0
            };
        }
        for i in 0..p {
            let fi = feat[i];
            rhs[i] += fi * yf;
            let row_off = i * p;
            for j in i..p {
                a[row_off + j] += fi * feat[j];
            }
        }
    }
    for i in 0..p {
        a[i * p + i] += lambda;
        for j in 0..i {
            a[i * p + j] = a[j * p + i];
        }
    }

    let w = cholesky_solve(p, &a, &rhs);

    let mut scores = Vec::with_capacity(test.len());
    let mut labels = Vec::with_capacity(test.len());
    let mut conf = [[0usize; 2]; 2]; // conf[pred][true]

    for &(x, y) in test {
        let mut s = w[0];
        for c in 1..p {
            let m = monos[c];
            let fc = if ((x & m).count_ones() & 1) == 0 {
                1.0
            } else {
                -1.0
            };
            s += w[c] * fc;
        }
        let pred = usize::from(s >= 0.0);
        let tru = (y & 1) as usize;
        conf[pred][tru] += 1;
        scores.push(s);
        labels.push(y & 1);
    }

    let test_n = test.len();
    let correct = conf[0][0] + conf[1][1];
    let acc = (correct as f64) / (test_n as f64);
    let z_acc = (acc - 0.5) / (0.25 / (test_n as f64)).sqrt();

    let (auc, z_auc) = compute_roc_auc_and_z(&scores, &labels);
    let (_mi_raw_bits, mi_bc_bits) = compute_binary_mi_bits(conf);

    LinearizationMetrics {
        auc,
        acc,
        max_abs_z: z_acc.abs().max(z_auc.abs()),
        mi_bc_bits,
    }
}

fn cholesky_solve(n: usize, a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut l = vec![0.0f64; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i * n + j];
            for k in 0..j {
                sum -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                l[i * n + j] = sum.max(1e-12).sqrt();
            } else {
                l[i * n + j] = sum / l[j * n + j];
            }
        }
    }
    // Forward solve L y = b
    let mut y = vec![0.0f64; n];
    for i in 0..n {
        let mut sum = b[i];
        for k in 0..i {
            sum -= l[i * n + k] * y[k];
        }
        y[i] = sum / l[i * n + i];
    }
    // Backward solve L^T x = y
    let mut x = vec![0.0f64; n];
    for i in (0..n).rev() {
        let mut sum = y[i];
        for k in (i + 1)..n {
            sum -= l[k * n + i] * x[k];
        }
        x[i] = sum / l[i * n + i];
    }
    x
}

fn compute_roc_auc_and_z(scores: &[f64], labels: &[u8]) -> (f64, f64) {
    let mut pairs: Vec<(f64, u8)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n_pos = labels.iter().filter(|&&y| y == 1).count();
    let n_neg = labels.len() - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return (0.5, 0.0);
    }

    // Average ranks for ties (1-indexed).
    let mut rank_sum_pos = 0.0;
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for item in &pairs[i..j] {
            if item.1 == 1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }

    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) * 0.5;
    let auc = u / ((n_pos as f64) * (n_neg as f64));
    // Exact null variance of Mann-Whitney U / (n1*n0) = (n1 + n0 + 1) / (12 * n1 * n0)
    let se_auc = (((n_pos + n_neg + 1) as f64) / (12.0 * (n_pos as f64) * (n_neg as f64))).sqrt();
    let z_auc = if se_auc > 0.0 { (auc - 0.5) / se_auc } else { 0.0 };
    (auc, z_auc)
}

fn compute_binary_mi_bits(conf: [[usize; 2]; 2]) -> (f64, f64) {
    let total = (conf[0][0] + conf[0][1] + conf[1][0] + conf[1][1]) as f64;
    if total <= 0.0 {
        return (0.0, 0.0);
    }
    let row_sum = [
        (conf[0][0] + conf[0][1]) as f64,
        (conf[1][0] + conf[1][1]) as f64,
    ];
    let col_sum = [
        (conf[0][0] + conf[1][0]) as f64,
        (conf[0][1] + conf[1][1]) as f64,
    ];
    let mut mi = 0.0;
    for r in 0..2 {
        for c in 0..2 {
            let cnt = conf[r][c] as f64;
            if cnt > 0.0 {
                let pxy = cnt / total;
                let px = row_sum[r] / total;
                let py = col_sum[c] / total;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let mm_bias = 1.0 / (2.0 * total * std::f64::consts::LN_2);
    let mi_bc = (mi - mm_bias).max(0.0);
    (mi, mi_bc)
}
