/// Exact statistical summaries: OLS linear regression, ROC AUC, and Miller-Madow
/// bias-corrected mutual information MI_bc (bits).

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub n: usize,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len().min(ys.len());
    if n < 2 {
        return OlsFit {
            slope: 0.0,
            intercept: 0.0,
            r2: 0.0,
            se_slope: 0.0,
            ci95_low: 0.0,
            ci95_high: 0.0,
            n,
        };
    }
    let nf = n as f64;
    let mx = xs.iter().take(n).sum::<f64>() / nf;
    let my = ys.iter().take(n).sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let err = ys[i] - (intercept + slope * xs[i]);
        sse += err * err;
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
    let t95 = 2.05; // conservative t-multiplier
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_low: slope - t95 * se_slope,
        ci95_high: slope + t95 * se_slope,
        n,
    }
}

/// Exact Mann-Whitney ROC AUC for binary labels (hit = true/false) vs real score.
pub fn roc_auc(scores: &[(f64, bool)]) -> f64 {
    let mut pos = 0u64;
    let mut neg = 0u64;
    for &(_, y) in scores {
        if y {
            pos += 1;
        } else {
            neg += 1;
        }
    }
    if pos == 0 || neg == 0 {
        return 0.5;
    }
    let mut sorted = scores.to_vec();
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < sorted.len() {
        let mut j = i + 1;
        while j < sorted.len() && (sorted[j].0 - sorted[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for item in &sorted[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (pos as f64) * ((pos + 1) as f64) / 2.0;
    u / ((pos as f64) * (neg as f64))
}

/// Miller-Madow bias-corrected mutual information MI_bc (in bits) between two discrete variables.
pub fn mutual_info_bc_bits(pairs: &[(usize, usize)], bx: usize, by: usize) -> f64 {
    let n = pairs.len();
    if n == 0 || bx == 0 || by == 0 {
        return 0.0;
    }
    let nf = n as f64;
    let mut joint = vec![0usize; bx * by];
    let mut marg_x = vec![0usize; bx];
    let mut marg_y = vec![0usize; by];
    for &(x, y) in pairs {
        let xi = x.min(bx - 1);
        let yi = y.min(by - 1);
        joint[xi * by + yi] += 1;
        marg_x[xi] += 1;
        marg_y[yi] += 1;
    }
    let mut mi = 0.0f64;
    for x in 0..bx {
        if marg_x[x] == 0 {
            continue;
        }
        let px = (marg_x[x] as f64) / nf;
        for y in 0..by {
            let c = joint[x * by + y];
            if c == 0 {
                continue;
            }
            let py = (marg_y[y] as f64) / nf;
            let pxy = (c as f64) / nf;
            mi += pxy * (pxy / (px * py)).log2();
        }
    }
    let bias = (((bx - 1) * (by - 1)) as f64) / (2.0 * nf * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}
