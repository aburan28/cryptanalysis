//! Exact ordinary least-squares regression and summary statistics.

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
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = if n > 2 && sxx > 0.0 {
        ((sse / ((n - 2) as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let half = 1.96 * se_slope;
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_low: slope - half,
        ci95_high: slope + half,
        n,
    }
}

pub fn ols_to_json(fit: &OlsFit) -> String {
    format!(
        "{{\"slope\":{:.6},\"intercept\":{:.6},\"r2\":{:.6},\"se_slope\":{:.6},\"ci95_low\":{:.6},\"ci95_high\":{:.6},\"n\":{}}}",
        fit.slope, fit.intercept, fit.r2, fit.se_slope, fit.ci95_low, fit.ci95_high, fit.n
    )
}
