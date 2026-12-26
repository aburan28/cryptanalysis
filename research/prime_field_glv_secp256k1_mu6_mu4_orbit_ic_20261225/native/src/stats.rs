//! Exact OLS regression (slope, intercept, R^2, 95% CI) and zero-dep JSON formatting helpers.

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_lo: f64,
    pub ci_hi: f64,
    pub n: usize,
}

/// Fit y = intercept + slope * x by OLS, computing R^2 and 95% t-interval (approx t=1.96..2.78).
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n < 2 {
        return OlsFit {
            slope: 0.0,
            intercept: 0.0,
            r2: 0.0,
            ci_lo: 0.0,
            ci_hi: 0.0,
            n,
        };
    }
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
        let pred = intercept + slope * xs[i];
        let err = ys[i] - pred;
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = (n as i32 - 2).max(1) as f64;
    let se_slope = if sxx > 0.0 {
        ((sse / df) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = match n.saturating_sub(2) {
        0 | 1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7..=10 => 2.262,
        11..=20 => 2.093,
        21..=40 => 2.021,
        _ => 1.960,
    };
    OlsFit {
        slope,
        intercept,
        r2,
        ci_lo: slope - t_crit * se_slope,
        ci_hi: slope + t_crit * se_slope,
        n,
    }
}

pub fn ols_to_json(f: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"ci_lo\":{:.6},\"ci_hi\":{:.6},\"n\":{}}}",
        f.slope, f.intercept, f.r2, f.ci_lo, f.ci_hi, f.n
    )
}
