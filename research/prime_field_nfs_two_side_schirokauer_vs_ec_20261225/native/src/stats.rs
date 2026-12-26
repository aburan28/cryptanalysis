#![forbid(unsafe_code)]

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub r_squared: f64,
    pub ops30: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 => 12.706,
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11..=15 => 2.160,
        16..=25 => 2.086,
        26..=40 => 2.042,
        _ => 1.984,
    }
}

pub fn ols_log2(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    assert!(n >= 2);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
        let r = ys[i] - (intercept + slope * xs[i]);
        sse += r * r;
    }
    let r_squared = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t = t_crit_95(df);
    let ci_low = slope - t * se_slope;
    let ci_high = slope + t * se_slope;
    let ops30 = 2.0f64.powf(intercept + slope * 30.0);
    OlsFit {
        slope,
        intercept,
        ci_low,
        ci_high,
        r_squared,
        ops30,
        n,
    }
}

pub fn two_prop_z(k1: u64, n1: u64, k2: u64, n2: u64) -> f64 {
    if n1 == 0 || n2 == 0 {
        return 0.0;
    }
    let p1 = k1 as f64 / n1 as f64;
    let p2 = k2 as f64 / n2 as f64;
    let pp = (k1 + k2) as f64 / (n1 + n2) as f64;
    let var = pp * (1.0 - pp) * (1.0 / n1 as f64 + 1.0 / n2 as f64);
    if var <= 0.0 {
        0.0
    } else {
        (p1 - p2) / var.sqrt()
    }
}
