//! Exact statistical analysis: OLS log-log regression, deterministic bootstrap 95% CIs,
//! Mann-Whitney ROC-AUC, Miller-Madow bias-corrected MI, KS uniformity, and chi-squared.

use crate::fp::SplitMix64;

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci_low: f64,
    pub ci_high: f64,
    pub n: usize,
}

/// Ordinary least squares on `(xs, ys)` with deterministic bootstrap 95% CI on slope.
pub fn ols_with_bootstrap(
    xs: &[f64],
    ys: &[f64],
    n_boot: usize,
    seed: u64,
) -> OlsFit {
    let n = xs.len();
    assert!(n >= 2 && n == ys.len());
    let (slope, intercept, r2) = ols_raw(xs, ys);
    if n_boot == 0 {
        return OlsFit {
            slope,
            intercept,
            r2,
            ci_low: slope,
            ci_high: slope,
            n,
        };
    }
    let mut rng = SplitMix64::new(seed);
    let mut slopes = Vec::with_capacity(n_boot);
    let mut bx = vec![0.0; n];
    let mut by = vec![0.0; n];
    for _ in 0..n_boot {
        for i in 0..n {
            let idx = rng.gen_range(n as u64) as usize;
            bx[i] = xs[idx];
            by[i] = ys[idx];
        }
        let (bs, _, _) = ols_raw(&bx, &by);
        if bs.is_finite() {
            slopes.push(bs);
        }
    }
    slopes.sort_by(|a, b| a.total_cmp(b));
    let lo_idx = ((slopes.len() as f64) * 0.025).floor() as usize;
    let hi_idx = (((slopes.len() as f64) * 0.975).ceil() as usize).min(slopes.len() - 1);
    OlsFit {
        slope,
        intercept,
        r2,
        ci_low: slopes[lo_idx],
        ci_high: slopes[hi_idx],
        n,
    }
}

pub fn ols_raw(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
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
    if sxx <= 1e-18 {
        return (f64::NAN, my, 0.0);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let r2 = if syy <= 1e-18 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (slope, intercept, r2)
}

/// Exact Mann-Whitney U ROC-AUC for continuous `scores` predicting binary `labels`.
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    assert_eq!(scores.len(), labels.len());
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut n_pos = 0u64;
    let mut n_neg = 0u64;
    for &(_, lab) in &pairs {
        if lab {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        // Average 1-based rank for tie group [i, j).
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for &(_, lab) in &pairs[i..j] {
            if lab {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - (n_pos as f64) * ((n_pos as f64) + 1.0) / 2.0;
    u / ((n_pos as f64) * (n_neg as f64))
}

/// Miller-Madow bias-corrected mutual information `MI_bc(X; Y)` in bits on discrete bins.
pub fn mi_miller_madow_bits(xs: &[usize], nx: usize, ys: &[usize], ny: usize) -> (f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if n <= 0.0 {
        return (0.0, 0.0);
    }
    let mut joint = vec![0u64; nx * ny];
    let mut cx = vec![0u64; nx];
    let mut cy = vec![0u64; ny];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * ny + y] += 1;
        cx[x] += 1;
        cy[y] += 1;
    }
    let mut mi_raw = 0.0;
    for x in 0..nx {
        if cx[x] == 0 {
            continue;
        }
        let px = (cx[x] as f64) / n;
        for y in 0..ny {
            let cnt = joint[x * ny + y];
            if cnt == 0 {
                continue;
            }
            let pxy = (cnt as f64) / n;
            let py = (cy[y] as f64) / n;
            mi_raw += pxy * (pxy / (px * py)).log2();
        }
    }
    let active_x = cx.iter().filter(|&&v| v > 0).count().max(1);
    let active_y = cy.iter().filter(|&&v| v > 0).count().max(1);
    let bias = ((active_x - 1) * (active_y - 1)) as f64 / (2.0 * n * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - bias).max(0.0);
    (mi_raw, mi_bc)
}

/// One-sample Kolmogorov-Smirnov test of `us in [0, 1)` against `Uniform(0, 1)`.
/// Returns `(d_ks, z_stat, p_value_asymptotic)`.
pub fn ks_uniform_test(us: &[f64]) -> (f64, f64, f64) {
    let n = us.len();
    assert!(n > 0);
    let mut sorted = us.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let nf = n as f64;
    let mut d = 0.0f64;
    for (i, &u) in sorted.iter().enumerate() {
        let d_plus = ((i + 1) as f64 / nf - u).abs();
        let d_minus = (u - (i as f64 / nf)).abs();
        d = d.max(d_plus).max(d_minus);
    }
    let sqrtn = nf.sqrt();
    // Stephens' continuity-corrected lambda for asymptotic Kolmogorov distribution.
    let lam = (sqrtn + 0.12 + 0.11 / sqrtn) * d;
    let mut p = 0.0;
    for k in 1..=100 {
        let kf = k as f64;
        let term = (-2.0 * kf * kf * lam * lam).exp();
        if k % 2 == 1 {
            p += term;
        } else {
            p -= term;
        }
        if term < 1e-15 {
            break;
        }
    }
    let p_val = (2.0 * p).clamp(0.0, 1.0);
    (d, sqrtn * d, p_val)
}

/// Approximate standard normal upper-tail survival probability `P(Z >= z)` via Abramowitz-Stegun.
pub fn normal_sf(z: f64) -> f64 {
    0.5 * erfc_approx(z / std::f64::consts::SQRT_2)
}

fn erfc_approx(x: f64) -> f64 {
    let ax = x.abs();
    let t = 1.0 / (1.0 + 0.5 * ax);
    let tau = t
        * (-ax * ax - 1.265_512_23
            + t * (1.000_023_68
                + t * (0.374_091_96
                    + t * (0.096_784_18
                        + t * (-0.186_288_06
                            + t * (0.278_868_07
                                + t * (-1.135_203_98
                                    + t * (1.488_515_87
                                        + t * (-0.822_152_23 + t * 0.170_872_77)))))))))
            .exp();
    if x >= 0.0 {
        tau
    } else {
        2.0 - tau
    }
}

/// Wilson-Hilferty cube-root normal approximation for chi-squared upper-tail p-value.
pub fn chi2_sf(chi2: f64, df: usize) -> f64 {
    if df == 0 {
        return 1.0;
    }
    let k = df as f64;
    let ratio = (chi2 / k).max(0.0);
    let z = (ratio.cbrt() - (1.0 - 2.0 / (9.0 * k))) / (2.0 / (9.0 * k)).sqrt();
    normal_sf(z)
}
