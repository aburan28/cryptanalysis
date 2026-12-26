#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
        let err = y - (slope * x + intercept);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let dof = (xs.len() as f64 - 2.0).max(1.0);
    let se = if sxx > 0.0 {
        (sse / dof / sxx).sqrt()
    } else {
        0.0
    };
    let t_approx = 1.96;
    OlsFit {
        slope,
        r2,
        ci95_lo: slope - t_approx * se,
        ci95_hi: slope + t_approx * se,
    }
}

/// Exact ROC-AUC via mid-rank Mann-Whitney U statistic.
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let n_pos = labels.iter().filter(|&&b| b).count();
    let n_neg = labels.len() - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut idx: Vec<usize> = (0..scores.len()).collect();
    idx.sort_by(|&i, &j| scores[i].total_cmp(&scores[j]));
    let mut rank_sum_pos = 0.0;
    let mut i = 0;
    while i < idx.len() {
        let mut j = i + 1;
        while j < idx.len() && scores[idx[j]] == scores[idx[i]] {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for &k in &idx[i..j] {
            if labels[k] {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) / 2.0;
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Normal-approx Z-score of Mann-Whitney ROC-AUC against null `0.5`.
pub fn auc_z_score(auc: f64, labels: &[bool]) -> f64 {
    let n_pos = labels.iter().filter(|&&b| b).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos <= 0.0 || n_neg <= 0.0 {
        return 0.0;
    }
    let var = (n_pos + n_neg + 1.0) / (12.0 * n_pos * n_neg);
    (auc - 0.5) / var.sqrt()
}

/// Miller-Madow bias-corrected mutual information `MI_bc` in bits between a continuous score
/// in `[0, 1]` (discretized into `bins` equal-width bins) and a binary label.
pub fn mi_miller_madow_bits(scores: &[f64], labels: &[bool], bins: usize) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let n = scores.len() as f64;
    if n == 0.0 || bins == 0 {
        return 0.0;
    }
    let mut joint = vec![[0usize; 2]; bins];
    let mut bx = vec![0usize; bins];
    let mut by = [0usize; 2];
    for (&s, &lbl) in scores.iter().zip(labels.iter()) {
        let mut b = (s * (bins as f64)).floor() as isize;
        if b < 0 {
            b = 0;
        }
        if b as usize >= bins {
            b = (bins - 1) as isize;
        }
        let bu = b as usize;
        let y = usize::from(lbl);
        joint[bu][y] += 1;
        bx[bu] += 1;
        by[y] += 1;
    }
    let mut mi = 0.0;
    let mut nonzero_joint = 0usize;
    let mut nonzero_x = 0usize;
    for b in 0..bins {
        if bx[b] > 0 {
            nonzero_x += 1;
        }
        for y in 0..2 {
            let c = joint[b][y];
            if c > 0 {
                nonzero_joint += 1;
                let pxy = (c as f64) / n;
                let px = (bx[b] as f64) / n;
                let py = (by[y] as f64) / n;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let nonzero_y = by.iter().filter(|&&c| c > 0).count();
    let dof = (nonzero_joint as isize - nonzero_x as isize - nonzero_y as isize + 1).max(0) as f64;
    let bias = dof / (2.0 * n * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

pub fn pearson_r_and_z(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n < 3.0 {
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
    let z = 0.5 * ((1.0 + r) / (1.0 - r)).ln() * (n - 3.0).sqrt();
    (r, z)
}

pub fn binary_match_z(hits: usize, total: usize, expected_p: f64) -> f64 {
    if total == 0 || expected_p <= 0.0 || expected_p >= 1.0 {
        return 0.0;
    }
    let n = total as f64;
    let mean = n * expected_p;
    let sd = (n * expected_p * (1.0 - expected_p)).sqrt();
    if sd <= 0.0 {
        0.0
    } else {
        (hits as f64 - mean) / sd
    }
}
