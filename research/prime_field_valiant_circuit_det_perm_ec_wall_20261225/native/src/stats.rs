//! Statistical utilities: OLS regression with 95% CI, exact rank-sum ROC-AUC & Z-score,
//! and Miller-Madow bias-corrected mutual information.

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 2);
    let nf = n as f64;
    let mean_x = xs.iter().sum::<f64>() / nf;
    let mean_y = ys.iter().sum::<f64>() / nf;

    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mean_x;
        let dy = y - mean_y;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = mean_y - slope * mean_x;

    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (intercept + slope * x);
        sse += resid * resid;
    }
    let r2 = if syy > 1e-18 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let se_slope = if n > 2 && sxx > 0.0 {
        (sse / ((n - 2) as f64 * sxx)).sqrt()
    } else {
        0.0
    };
    // Conservative t_0.975 multiplier (exact 1.96 for large n, 2.09..2.31 for moderate n)
    let t_mult = if n <= 5 {
        3.182
    } else if n <= 10 {
        2.306
    } else if n <= 20 {
        2.101
    } else {
        2.056
    };
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - t_mult * se_slope,
        ci95_hi: slope + t_mult * se_slope,
    }
}

/// Exact rank-sum ROC-AUC and normal Z-score for binary labels (false=0, true=1).
pub fn roc_auc_and_z(scores: &[f64], labels: &[bool]) -> (f64, f64) {
    let n = scores.len();
    assert_eq!(n, labels.len());
    let n1 = labels.iter().filter(|&&b| b).count() as f64;
    let n0 = (n as f64) - n1;
    if n0 == 0.0 || n1 == 0.0 {
        return (0.5, 0.0);
    }
    let mut pairs: Vec<(f64, bool)> = scores.iter().copied().zip(labels.iter().copied()).collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut rank_sum_pos = 0.0;
    let mut tie_term = 0.0;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let t = (j - i) as f64;
        if t > 1.0 {
            tie_term += t * t * t - t;
        }
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }

    let u1 = rank_sum_pos - n1 * (n1 + 1.0) / 2.0;
    let auc = u1 / (n0 * n1);
    let nf = n as f64;
    let var_u = (n0 * n1 / 12.0) * ((nf + 1.0) - tie_term / (nf * (nf - 1.0)));
    let z = if var_u > 0.0 {
        (u1 - 0.5 * n0 * n1) / var_u.sqrt()
    } else {
        0.0
    };
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information (in bits) between continuous scores
/// (discretized into `bins` equal-width buckets on [0, 1]) and binary labels.
pub fn mutual_info_bc(scores_unit: &[f64], labels: &[bool], bins: usize) -> f64 {
    let n = scores_unit.len();
    assert_eq!(n, labels.len());
    if n == 0 || bins < 2 {
        return 0.0;
    }
    let mut joint = vec![[0usize; 2]; bins];
    let mut marg_x = vec![0usize; bins];
    let mut marg_y = [0usize; 2];
    for (&s, &lab) in scores_unit.iter().zip(labels.iter()) {
        let b = ((s.clamp(0.0, 0.999_999_999) * (bins as f64)) as usize).min(bins - 1);
        let y = usize::from(lab);
        joint[b][y] += 1;
        marg_x[b] += 1;
        marg_y[y] += 1;
    }
    let nf = n as f64;
    let mut mi_raw = 0.0;
    let mut nonempty_x = 0usize;
    let mut nonempty_y = 0usize;
    for &c in &marg_x {
        if c > 0 {
            nonempty_x += 1;
        }
    }
    for &c in &marg_y {
        if c > 0 {
            nonempty_y += 1;
        }
    }
    for (b, counts) in joint.iter().enumerate() {
        for (y, &c) in counts.iter().enumerate() {
            if c > 0 {
                let pxy = (c as f64) / nf;
                let px = (marg_x[b] as f64) / nf;
                let py = (marg_y[y] as f64) / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let df = nonempty_x.saturating_sub(1) * nonempty_y.saturating_sub(1);
    let bias = (df as f64) / (2.0 * nf * std::f64::consts::LN_2);
    (mi_raw - bias).max(0.0)
}
