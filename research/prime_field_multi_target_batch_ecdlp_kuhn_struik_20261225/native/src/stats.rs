//! Exact statistical estimators: OLS slope/SE, Welch Z, Mann-Whitney ROC AUC,
//! Hanley-McNeil null Z, and Miller-Madow bias-corrected mutual information MI_bc.

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub se_slope: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    assert!(xs.len() >= 2);
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let se_slope = if xs.len() > 2 && sxx > 0.0 {
        ((sse / ((xs.len() - 2) as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    OlsFit { slope, se_slope }
}

pub fn mean(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

pub fn variance(xs: &[f64]) -> f64 {
    if xs.len() < 2 {
        return 0.0;
    }
    let m = mean(xs);
    xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / ((xs.len() - 1) as f64)
}

/// Two-sample Welch Z/t statistic: (mean(a) - mean(b)) / sqrt(var(a)/na + var(b)/nb).
pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let ma = mean(a);
    let mb = mean(b);
    let va = variance(a);
    let vb = variance(b);
    let se = (va / (a.len() as f64) + vb / (b.len() as f64)).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (ma - mb) / se
    }
}

/// Exact Mann-Whitney U ROC AUC (with midrank tie handling) and Hanley-McNeil null Z-score.
pub fn roc_auc_and_z(features: &[u64], labels: &[u8]) -> (f64, f64) {
    assert_eq!(features.len(), labels.len());
    let n = features.len();
    let mut pairs: Vec<(u64, u8)> = features
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_unstable_by_key(|&(v, _)| v);

    let mut n1 = 0u64;
    let mut n0 = 0u64;
    for &(_, y) in &pairs {
        if y != 0 {
            n1 += 1;
        } else {
            n0 += 1;
        }
    }
    if n0 == 0 || n1 == 0 {
        return (0.5, 0.0);
    }

    let mut rank_sum_1 = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        // 1-indexed average rank for indices [i, j)
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        let mut c1 = 0u64;
        for &(_, y) in &pairs[i..j] {
            if y != 0 {
                c1 += 1;
            }
        }
        rank_sum_1 += (c1 as f64) * avg_rank;
        i = j;
    }

    let u1 = rank_sum_1 - ((n1 as f64) * ((n1 + 1) as f64)) / 2.0;
    let auc = u1 / ((n0 as f64) * (n1 as f64));
    let se_null = (((n0 + n1 + 1) as f64) / (12.0 * (n0 as f64) * (n1 as f64))).sqrt();
    let z = if se_null > 0.0 {
        (auc - 0.5) / se_null
    } else {
        0.0
    };
    (auc, z)
}

/// Miller-Madow bias-corrected mutual information MI_bc (in bits) between a u64 feature
/// discretized into `num_bins` equal-width bins over `[0, domain_max)` and binary label.
pub fn mi_bc_bits(features: &[u64], labels: &[u8], domain_max: u64, num_bins: usize) -> f64 {
    let n = features.len();
    if n == 0 || domain_max == 0 || num_bins < 2 {
        return 0.0;
    }
    let mut c0 = vec![0usize; num_bins];
    let mut c1 = vec![0usize; num_bins];
    let mut tot0 = 0usize;
    let mut tot1 = 0usize;
    for (&x, &y) in features.iter().zip(labels.iter()) {
        let b = (((x as u128) * (num_bins as u128)) / (domain_max as u128)) as usize;
        let b = b.min(num_bins - 1);
        if y == 0 {
            c0[b] += 1;
            tot0 += 1;
        } else {
            c1[b] += 1;
            tot1 += 1;
        }
    }
    if tot0 == 0 || tot1 == 0 {
        return 0.0;
    }
    let nf = n as f64;
    let p0 = (tot0 as f64) / nf;
    let p1 = (tot1 as f64) / nf;
    let mut mi_raw = 0.0f64;
    let mut non_empty_bins = 0usize;
    for b in 0..num_bins {
        let cb = c0[b] + c1[b];
        if cb == 0 {
            continue;
        }
        non_empty_bins += 1;
        let pb = (cb as f64) / nf;
        if c0[b] > 0 {
            let pxy = (c0[b] as f64) / nf;
            mi_raw += pxy * (pxy / (pb * p0)).log2();
        }
        if c1[b] > 0 {
            let pxy = (c1[b] as f64) / nf;
            mi_raw += pxy * (pxy / (pb * p1)).log2();
        }
    }
    // Miller-Madow bias correction for (non_empty_bins x 2) contingency table
    let df = (non_empty_bins.saturating_sub(1)) as f64;
    let bias = df / (2.0 * nf * std::f64::consts::LN_2);
    (mi_raw - bias).max(0.0)
}
