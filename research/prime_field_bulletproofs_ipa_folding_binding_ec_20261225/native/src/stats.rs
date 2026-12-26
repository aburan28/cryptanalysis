/// Exact ROC-AUC via Mann-Whitney U statistic with tie handling, plus Hanley-McNeil SE.
pub fn roc_auc_with_se(scores: &[f64], labels: &[u8]) -> (f64, f64) {
    debug_assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n_pos = labels.iter().filter(|&&y| y == 1).count() as f64;
    let n_neg = labels.iter().filter(|&&y| y == 0).count() as f64;
    if n_pos == 0.0 || n_neg == 0.0 {
        return (0.5, 0.5);
    }

    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    let n = pairs.len();
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_tie = pairs[i..j].iter().filter(|p| p.1 == 1).count() as f64;
        rank_sum_pos += pos_in_tie * avg_rank;
        i = j;
    }

    let u = rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0;
    let auc = u / (n_pos * n_neg);
    // Null SE under H0 (AUC = 0.5): sqrt((n_pos + n_neg + 1) / (12 * n_pos * n_neg))
    let se_null = ((n_pos + n_neg + 1.0) / (12.0 * n_pos * n_neg)).sqrt();
    (auc, se_null)
}

/// Miller-Madow bias-corrected mutual information `I(X_binned; Y)` in bits (clamped >= 0).
pub fn mi_miller_madow_bits(scores: &[f64], labels: &[u8], bins: usize) -> f64 {
    let n = scores.len();
    if n == 0 || bins == 0 {
        return 0.0;
    }
    let mut counts = vec![[0usize; 2]; bins];
    let mut y_counts = [0usize; 2];
    for (&s, &y) in scores.iter().zip(labels.iter()) {
        let clamped = s.clamp(0.0, 1.0 - 1e-12);
        let b = ((clamped * bins as f64) as usize).min(bins - 1);
        let yi = usize::from(y != 0);
        counts[b][yi] += 1;
        y_counts[yi] += 1;
    }

    let nf = n as f64;
    let mut mi = 0.0f64;
    let mut nonzero_cells = 0usize;
    let mut nonzero_x = 0usize;
    let nonzero_y = usize::from(y_counts[0] > 0) + usize::from(y_counts[1] > 0);

    for row in &counts {
        let nx = row[0] + row[1];
        if nx == 0 {
            continue;
        }
        nonzero_x += 1;
        let px = nx as f64 / nf;
        for (yi, &c) in row.iter().enumerate() {
            if c > 0 {
                nonzero_cells += 1;
                let pxy = c as f64 / nf;
                let py = y_counts[yi] as f64 / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }

    // Miller-Madow bias correction for MI: (df / (2 * n * ln 2)) where df = (k_xy - 1) - (k_x - 1) - (k_y - 1)
    let df = nonzero_cells as isize - nonzero_x as isize - nonzero_y as isize + 1;
    let bias = if df > 0 {
        (df as f64) / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - bias).max(0.0)
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub slope_se: f64,
    pub r2: f64,
}

/// Ordinary least squares `y = intercept + slope * x`.
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    debug_assert_eq!(xs.len(), ys.len());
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
    if sxx == 0.0 {
        return OlsFit {
            slope: 0.0,
            slope_se: 0.0,
            r2: 0.0,
        };
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut rss = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let res = y - (intercept + slope * x);
        rss += res * res;
    }
    let dof = (n - 2.0).max(1.0);
    let slope_se = ((rss / dof) / sxx).sqrt();
    let r2 = if syy > 0.0 { 1.0 - rss / syy } else { 1.0 };
    OlsFit {
        slope,
        slope_se,
        r2,
    }
}
