#![forbid(unsafe_code)]

/// OLS linear regression y = intercept + slope * x with 95% CI and ops30 extrapolation.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub n: usize,
    pub slope: f64,
    pub intercept: f64,
    pub r_squared: f64,
    pub se_slope: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub log2_ops30: f64,
    pub ops30: f64,
}

fn t_crit_95(df: usize) -> f64 {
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
        11..=15 => 2.1604,
        16..=20 => 2.0930,
        21..=30 => 2.0452,
        _ => 1.9600,
    }
}

pub fn ols_log2(xs: &[f64], ys_log2: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys_log2.len());
    let n = xs.len();
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys_log2.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys_log2.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys_log2.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r_squared = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = if df > 0 { t_crit_95(df) } else { 0.0 };
    let ci95_low = slope - tc * se_slope;
    let ci95_high = slope + tc * se_slope;
    let log2_ops30 = intercept + 30.0 * slope;
    let ops30 = 2.0_f64.powf(log2_ops30);
    OlsFit {
        n,
        slope,
        intercept,
        r_squared,
        se_slope,
        ci95_low,
        ci95_high,
        log2_ops30,
        ops30,
    }
}

pub fn binomial_z_score(hits: u64, trials: u64, p0: f64) -> f64 {
    if trials == 0 {
        return 0.0;
    }
    let n = trials as f64;
    let mean = n * p0;
    let sd = (n * p0 * (1.0 - p0)).sqrt();
    if sd == 0.0 {
        0.0
    } else {
        ((hits as f64) - mean) / sd
    }
}
