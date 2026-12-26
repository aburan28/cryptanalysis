#![forbid(unsafe_code)]

/// Exact binomial Z-score: `(hits - n * p) / sqrt(n * p * (1 - p))`.
pub fn binomial_z(hits: u64, trials: u64, p_null: f64) -> f64 {
    if trials == 0 || p_null <= 0.0 || p_null >= 1.0 {
        return 0.0;
    }
    let nf = trials as f64;
    let expected = nf * p_null;
    let var = expected * (1.0 - p_null);
    if var <= 0.0 {
        return 0.0;
    }
    (hits as f64 - expected) / var.sqrt()
}

/// Exact binomial coefficient `binom(n, k)` in `f64` for small `k <= 6`.
pub fn binom_f64(n: u64, k: usize) -> f64 {
    let mut num = 1.0f64;
    let mut den = 1.0f64;
    for i in 0..k {
        num *= (n as f64) - (i as f64);
        den *= (i + 1) as f64;
    }
    num / den
}

/// Exact finite-field null probability for a uniformly random projective function
/// `[f] in P^{r-1}(F_p)` to have all `r` residual zeros in a factor base of signed size `fb_signed`.
/// Formula: `binom(fb_signed + r - 1, r) / (N * (p^r - 1)/(p - 1))`.
pub fn exact_splitting_null(p: u64, n_order: u64, fb_signed: u64, r: usize) -> f64 {
    let multiset_count = binom_f64(fb_signed + (r as u64) - 1, r);
    let mut proj_size = 0.0f64;
    let mut pw = 1.0f64;
    for _ in 0..r {
        proj_size += pw;
        pw *= p as f64;
    }
    multiset_count / ((n_order as f64) * proj_size)
}

/// Asymptotic null probability `(|B|/N)^r / r!`.
pub fn asymp_splitting_null(n_order: u64, fb_signed: u64, r: usize) -> f64 {
    let frac = (fb_signed as f64) / (n_order as f64);
    let mut fact = 1.0f64;
    for i in 2..=r {
        fact *= i as f64;
    }
    frac.powi(r as i32) / fact
}

/// OLS linear regression `y = intercept + slope * x` with 95% CI and 30-bit extrapolation.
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
    pub ops30_extrap: f64,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0 => 0.0,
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
        16..=20 => 2.101,
        21..=25 => 2.069,
        26..=30 => 2.048,
        31..=50 => 2.021,
        _ => 1.960,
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
    let r_squared = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let tc = t_crit_95(df);
    let ci95_low = slope - tc * se_slope;
    let ci95_high = slope + tc * se_slope;
    let log2_ops30 = intercept + slope * 30.0;
    let ops30_extrap = 2.0f64.powf(log2_ops30);
    OlsFit {
        n,
        slope,
        intercept,
        r_squared,
        se_slope,
        ci95_low,
        ci95_high,
        log2_ops30,
        ops30_extrap,
    }
}
