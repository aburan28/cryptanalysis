//! Exact statistics: OLS log-log scaling with 95% CI, ROC-AUC + Mann-Whitney Z,
//! Miller-Madow bias-corrected Mutual Information (bits), Pearson r + Z,
//! and paired Welch Z-score.

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

pub fn ols_log2(x_bits: &[f64], y_vals: &[f64]) -> OlsFit {
    assert_eq!(x_bits.len(), y_vals.len());
    let n = x_bits.len();
    assert!(n >= 3);
    let ys: Vec<f64> = y_vals.iter().map(|&v| v.max(1.0).log2()).collect();
    let mx = x_bits.iter().sum::<f64>() / (n as f64);
    let my = ys.iter().sum::<f64>() / (n as f64);

    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in x_bits.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in x_bits.iter().zip(ys.iter()) {
        let e = y - (intercept + slope * x);
        sse += e * e;
    }
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let se_slope = if n > 2 && sxx > 0.0 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = 1.96;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
        n,
    }
}

/// ROC-AUC and exact Mann-Whitney Z-score for binary labels `labels[i]` in {false, true}.
pub fn roc_auc_and_z(scores: &[f64], labels: &[bool]) -> (f64, f64) {
    assert_eq!(scores.len(), labels.len());
    let n = scores.len();
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n1 = labels.iter().filter(|&&b| b).count() as f64;
    let n0 = (n as f64) - n1;
    if n0 == 0.0 || n1 == 0.0 {
        return (0.5, 0.0);
    }

    // Average ranks for ties
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - n1 * (n1 + 1.0) / 2.0;
    let auc = u / (n0 * n1);
    let sigma_auc = ((n0 + n1 + 1.0) / (12.0 * n0 * n1)).sqrt();
    let z = if sigma_auc > 0.0 {
        (auc - 0.5) / sigma_auc
    } else {
        0.0
    };
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information (in bits) between a continuous
/// feature normalized to [0, 1) (binned into `num_bins`) and binary label `labels`.
pub fn mi_bc_bits(norm_vals: &[f64], labels: &[bool], num_bins: usize) -> f64 {
    assert_eq!(norm_vals.len(), labels.len());
    let n = norm_vals.len() as f64;
    if n == 0.0 || num_bins < 2 {
        return 0.0;
    }
    let mut counts = vec![[0usize; 2]; num_bins];
    let mut bin_tot = vec![0usize; num_bins];
    let mut lab_tot = [0usize; 2];
    for (&v, &b) in norm_vals.iter().zip(labels.iter()) {
        let idx = ((v.clamp(0.0, 0.999_999_999) * (num_bins as f64)) as usize).min(num_bins - 1);
        let c = usize::from(b);
        counts[idx][c] += 1;
        bin_tot[idx] += 1;
        lab_tot[c] += 1;
    }
    let mut mi = 0.0;
    let mut non_empty_bins = 0usize;
    for bin in 0..num_bins {
        if bin_tot[bin] > 0 {
            non_empty_bins += 1;
        }
        for c in 0..2 {
            let nij = counts[bin][c];
            if nij == 0 {
                continue;
            }
            let p_ij = (nij as f64) / n;
            let p_i = (bin_tot[bin] as f64) / n;
            let p_j = (lab_tot[c] as f64) / n;
            mi += p_ij * (p_ij / (p_i * p_j)).log2();
        }
    }
    let df = non_empty_bins.saturating_sub(1);
    let bias = (df as f64) / (2.0 * n * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

/// Pearson correlation r and Fisher-style Z = r * sqrt((n-2)/(1-r^2)).
pub fn pearson_r_and_z(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.len() < 3 {
        return (0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
    if sxx <= 0.0 || syy <= 0.0 {
        return (0.0, 0.0);
    }
    let r = (sxy / (sxx * syy).sqrt()).clamp(-0.999_999, 0.999_999);
    let z = r * ((n - 2.0) / (1.0 - r * r)).sqrt();
    (r, z)
}

/// Two-sample Welch Z-score between sample A and sample B (mean(B) - mean(A)) / SE.
pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    if a.len() < 2 || b.len() < 2 {
        return 0.0;
    }
    let na = a.len() as f64;
    let nb = b.len() as f64;
    let ma = a.iter().sum::<f64>() / na;
    let mb = b.iter().sum::<f64>() / nb;
    let va = a.iter().map(|&x| (x - ma).powi(2)).sum::<f64>() / (na - 1.0);
    let vb = b.iter().map(|&x| (x - mb).powi(2)).sum::<f64>() / (nb - 1.0);
    let se = (va / na + vb / nb).sqrt();
    if se <= 0.0 {
        0.0
    } else {
        (mb - ma) / se
    }
}
