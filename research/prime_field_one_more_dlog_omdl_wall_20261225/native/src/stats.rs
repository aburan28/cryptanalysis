#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub se_slope: f64,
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
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let resid = y - (intercept + slope * x);
        sse += resid * resid;
    }
    let df = (n - 2.0).max(1.0);
    let se_slope = if sxx > 0.0 {
        ((sse / df) / sxx).sqrt()
    } else {
        0.0
    };
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    OlsFit {
        slope,
        se_slope,
        r2,
    }
}

pub fn mean_std(xs: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let m = xs.iter().sum::<f64>() / n;
    if xs.len() < 2 {
        return (m, 0.0);
    }
    let var = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / (n - 1.0);
    (m, var.sqrt())
}

pub fn median(xs: &[f64]) -> f64 {
    let mut v = xs.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let (ma, sa) = mean_std(a);
    let (mb, sb) = mean_std(b);
    let denom = ((sa * sa) / (a.len() as f64) + (sb * sb) / (b.len() as f64)).sqrt();
    if denom == 0.0 {
        0.0
    } else {
        (ma - mb) / denom
    }
}

/// Exact ROC AUC (Mann-Whitney U with midranks for ties).
pub fn roc_auc(scores: &[f64], labels: &[u8]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, u8)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    for &(_, l) in &pairs {
        if l != 0 {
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
    let n = pairs.len();
    while i < n {
        let mut j = i + 1;
        while j < n && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let mut pos_in_group = 0u64;
        for &(_, l) in &pairs[i..j] {
            if l != 0 {
                pos_in_group += 1;
            }
        }
        rank_sum_pos += avg_rank * (pos_in_group as f64);
        i = j;
    }

    let u = rank_sum_pos - (n_pos as f64) * ((n_pos + 1) as f64) * 0.5;
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Miller-Madow bias-corrected mutual information I(X_binned; Y_binary) in bits.
pub fn mi_bc_bits(scores: &[f64], labels: &[u8], bins: usize) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let n = scores.len();
    if n == 0 || bins < 2 {
        return 0.0;
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| scores[i].total_cmp(&scores[j]));

    let mut counts = vec![[0u64; 2]; bins];
    for (rank, &orig) in idx.iter().enumerate() {
        let b = (rank * bins) / n;
        let lbl = usize::from(labels[orig] != 0);
        counts[b][lbl] += 1;
    }

    let nf = n as f64;
    let mut p_y = [0.0f64; 2];
    for c in &counts {
        p_y[0] += c[0] as f64;
        p_y[1] += c[1] as f64;
    }
    p_y[0] /= nf;
    p_y[1] /= nf;

    let mut mi_raw = 0.0f64;
    let mut active_bins = 0usize;
    for c in &counts {
        let bx = (c[0] + c[1]) as f64;
        if bx == 0.0 {
            continue;
        }
        active_bins += 1;
        let px = bx / nf;
        for (y, &py) in p_y.iter().enumerate() {
            if c[y] > 0 && py > 0.0 {
                let pxy = (c[y] as f64) / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    // Miller-Madow correction for (active_bins - 1) * (2 - 1) degrees of freedom:
    let df = active_bins.saturating_sub(1) as f64;
    let bias = df / (2.0 * nf * std::f64::consts::LN_2);
    (mi_raw - bias).max(0.0)
}
