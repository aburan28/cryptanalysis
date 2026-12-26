//! Exact OLS regression, Pearson correlation, ROC-AUC, and Miller-Madow MI_bc.

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub r2: f64,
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
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        0.0
    };
    OlsFit { slope, r2 }
}

pub fn mean(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

pub fn stdev(xs: &[f64]) -> f64 {
    if xs.len() < 2 {
        return 0.0;
    }
    let m = mean(xs);
    let v = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / ((xs.len() - 1) as f64);
    v.sqrt()
}

pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    assert_eq!(xs.len(), ys.len());
    if xs.len() < 2 {
        return 0.0;
    }
    let mx = mean(xs);
    let my = mean(ys);
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    let den = (dx2 * dy2).sqrt();
    if den > 0.0 {
        num / den
    } else {
        0.0
    }
}

/// Exact ROC-AUC via Mann-Whitney rank statistic with mid-ranks for ties.
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> (f64, f64) {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let n_pos = labels.iter().filter(|&&l| l).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return (0.5, 0.0);
    }

    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0;
    let auc = u / (n_pos * n_neg);
    let se = ((n_pos + n_neg + 1.0) / (12.0 * n_pos * n_neg)).sqrt();
    let z = if se > 0.0 { (auc - 0.5) / se } else { 0.0 };
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information (in bits) between discrete bins.
pub fn miller_madow_mi_bits(xs: &[usize], ys: &[usize], nx: usize, ny: usize) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n <= 0.0 {
        return 0.0;
    }
    let mut joint = vec![0usize; nx * ny];
    let mut mx = vec![0usize; nx];
    let mut my = vec![0usize; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        mx[x] += 1;
        my[y] += 1;
    }
    let mut mi = 0.0;
    let mut k_joint = 0usize;
    for x in 0..nx {
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c > 0 {
                k_joint += 1;
                let pxy = (c as f64) / n;
                let px = (mx[x] as f64) / n;
                let py = (my[y] as f64) / n;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let kx = mx.iter().filter(|&&c| c > 0).count();
    let ky = my.iter().filter(|&&c| c > 0).count();
    let dof = (k_joint as isize) - (kx as isize) - (ky as isize) + 1;
    let corr = if dof > 0 {
        (dof as f64) / (2.0 * n * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - corr).max(0.0)
}
