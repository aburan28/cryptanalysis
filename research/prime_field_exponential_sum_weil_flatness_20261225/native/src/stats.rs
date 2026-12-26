#![forbid(unsafe_code)]

#[derive(Clone, Debug)]
pub struct OlsResult {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

fn t_crit_975(df: usize) -> f64 {
    match df {
        0 => f64::NAN,
        1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        19 => 2.0930,
        20 => 2.0860,
        21 => 2.0796,
        22 => 2.0739,
        23 => 2.0687,
        24 => 2.0639,
        25 => 2.0595,
        26 => 2.0555,
        27 => 2.0518,
        28 => 2.0484,
        29 => 2.0452,
        30 => 2.0423,
        _ => 1.9600,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsResult {
    let n = xs.len();
    assert!(n == ys.len() && n >= 3, "need >= 3 points for OLS");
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
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = if sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let half = t_crit_975(df) * se_slope;
    OlsResult {
        slope,
        intercept,
        r2,
        ci95_low: slope - half,
        ci95_high: slope + half,
        n,
    }
}

/// Exact Mann-Whitney U ROC-AUC with midrank tie handling.
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let n = scores.len();
    let n_pos = labels.iter().filter(|&&b| b).count();
    let n_neg = n - n_pos;
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| {
        scores[i]
            .partial_cmp(&scores[j])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && scores[idx[j]] == scores[idx[i]] {
            j += 1;
        }
        // 1-indexed average rank for tied block [i, j)
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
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

/// Exact discrete mutual information in bits with Miller-Madow bias correction.
pub fn mi_bc_bits(xs: &[usize], nx: usize, ys: &[usize], ny: usize) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    if n == 0 || nx <= 1 || ny <= 1 {
        return (0.0, 0.0);
    }
    let mut joint = vec![0usize; nx * ny];
    let mut px = vec![0usize; nx];
    let mut py = vec![0usize; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        debug_assert!(x < nx && y < ny);
        joint[x * ny + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let nf = n as f64;
    let mut mi_raw = 0.0;
    for x in 0..nx {
        if px[x] == 0 {
            continue;
        }
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c == 0 {
                continue;
            }
            let pxy = (c as f64) / nf;
            let p_x = (px[x] as f64) / nf;
            let p_y = (py[y] as f64) / nf;
            mi_raw += pxy * (pxy / (p_x * p_y)).log2();
        }
    }
    let kx_nz = px.iter().filter(|&&c| c > 0).count();
    let ky_nz = py.iter().filter(|&&c| c > 0).count();
    let df = kx_nz.saturating_sub(1) * ky_nz.saturating_sub(1);
    let bias = (df as f64) / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - bias).max(0.0);
    (mi_raw, mi_bc)
}

/// Quantile-bin continuous scores into `nbins` equal-count bins.
pub fn quantile_bins(vals: &[f64], nbins: usize) -> Vec<usize> {
    let n = vals.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&i, &j| {
        vals[i]
            .partial_cmp(&vals[j])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut bins = vec![0usize; n];
    for (rank, &pos) in idx.iter().enumerate() {
        let b = (rank * nbins) / n;
        bins[pos] = b.min(nbins - 1);
    }
    bins
}
