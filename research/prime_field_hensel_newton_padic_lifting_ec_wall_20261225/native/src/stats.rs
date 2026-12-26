#![forbid(unsafe_code)]

/// Ordinary least squares linear regression `y = slope * x + intercept`.
pub fn ols_regression(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len().min(ys.len());
    if n < 2 {
        return (0.0, 0.0, 0.0);
    }
    let nf = n as f64;
    let mx = xs.iter().take(n).sum::<f64>() / nf;
    let my = ys.iter().take(n).sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx <= 1e-18 {
        return (0.0, my, 0.0);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let r2 = if syy <= 1e-18 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (slope, intercept, r2)
}

/// Exact ROC AUC via Mann–Whitney U rank statistic with tie handling.
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let n = scores.len().min(labels.len());
    if n == 0 {
        return 0.5;
    }
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    for &(_, lab) in &pairs {
        if lab {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }

    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for &(_, lab) in &pairs[i..j] {
            if lab {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) / 2.0;
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Miller–Madow bias-corrected mutual information in bits on `bins x bins` uniform-range bins.
pub fn miller_madow_mi_bits(xs: &[f64], ys: &[f64], bins: usize) -> f64 {
    let n = xs.len().min(ys.len());
    if n == 0 || bins < 2 {
        return 0.0;
    }
    let mut joint = vec![0usize; bins * bins];
    let mut mx = vec![0usize; bins];
    let mut my = vec![0usize; bins];
    for i in 0..n {
        let bx = ((xs[i].clamp(0.0, 1.0 - 1e-12)) * (bins as f64)) as usize;
        let by = ((ys[i].clamp(0.0, 1.0 - 1e-12)) * (bins as f64)) as usize;
        let bx = bx.min(bins - 1);
        let by = by.min(bins - 1);
        joint[bx * bins + by] += 1;
        mx[bx] += 1;
        my[by] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    let mut k_xy = 0usize;
    for a in 0..bins {
        for b in 0..bins {
            let c = joint[a * bins + b];
            if c > 0 {
                k_xy += 1;
                let pxy = (c as f64) / nf;
                let px = (mx[a] as f64) / nf;
                let py = (my[b] as f64) / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let k_x = mx.iter().filter(|&&c| c > 0).count();
    let k_y = my.iter().filter(|&&c| c > 0).count();
    let df = (k_xy as f64) - (k_x as f64) - (k_y as f64) + 1.0;
    let bias = df.max(0.0) / (2.0 * nf * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

/// Pearson correlation `r` and Fisher/t-approximated Z-score `r * sqrt(n - 2) / sqrt(1 - r^2)`.
pub fn pearson_z(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len().min(ys.len());
    if n < 3 {
        return (0.0, 0.0);
    }
    let nf = n as f64;
    let mx = xs.iter().take(n).sum::<f64>() / nf;
    let my = ys.iter().take(n).sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx <= 1e-18 || syy <= 1e-18 {
        return (0.0, 0.0);
    }
    let r = (sxy / (sxx * syy).sqrt()).clamp(-0.999999999, 0.999999999);
    let z = r * ((n - 2) as f64).sqrt() / (1.0 - r * r).sqrt();
    (r, z)
}
