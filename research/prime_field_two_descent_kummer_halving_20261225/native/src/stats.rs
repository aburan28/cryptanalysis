//! Statistical estimators: exact Shannon MI, Miller--Madow bias-corrected `MI_bc`,
//! binary ROC `AUC`, standardized `Z`-scores, and OLS log-log scaling regression.

#[derive(Clone, Debug)]
pub struct LeakageMetric {
    pub mi_raw_bits: f64,
    pub mi_bc_bits: f64,
    pub auc: Option<f64>,
    pub z_score: f64,
    pub n: usize,
    pub obs_states: usize,
    pub tgt_states: usize,
}

/// Compute exact Shannon MI, Miller--Madow bias-corrected `MI_bc`, optional binary ROC `AUC`,
/// and standardized `Z`-score from paired discrete `(obs, tgt)` samples.
#[must_use]
pub fn compute_leakage(obs: &[usize], tgt: &[usize], obs_bins: usize, tgt_bins: usize) -> LeakageMetric {
    assert_eq!(obs.len(), tgt.len());
    let n = obs.len();
    assert!(n > 0);
    let nf = n as f64;

    let mut joint = vec![0usize; obs_bins * tgt_bins];
    let mut row_sum = vec![0usize; obs_bins];
    let mut col_sum = vec![0usize; tgt_bins];

    for (&o, &t) in obs.iter().zip(tgt.iter()) {
        joint[o * tgt_bins + t] += 1;
        row_sum[o] += 1;
        col_sum[t] += 1;
    }

    let mut mi_raw = 0.0f64;
    let mut nz_joint = 0usize;
    let mut chi2 = 0.0f64;

    for i in 0..obs_bins {
        if row_sum[i] == 0 {
            continue;
        }
        let pi = (row_sum[i] as f64) / nf;
        for j in 0..tgt_bins {
            if col_sum[j] == 0 {
                continue;
            }
            let pj = (col_sum[j] as f64) / nf;
            let exp = pi * pj * nf;
            let count = joint[i * tgt_bins + j];
            if count > 0 {
                nz_joint += 1;
                let pij = (count as f64) / nf;
                mi_raw += pij * (pij / (pi * pj)).log2();
            }
            let diff = (count as f64) - exp;
            if exp > 0.0 {
                chi2 += (diff * diff) / exp;
            }
        }
    }

    let nz_rows = row_sum.iter().filter(|&&c| c > 0).count();
    let nz_cols = col_sum.iter().filter(|&&c| c > 0).count();

    // Miller--Madow bias correction: df_eff / (2 N ln 2), clamped at 0.
    let df_eff = if nz_rows <= 1 || nz_cols <= 1 {
        0usize
    } else {
        let raw_df = (nz_rows - 1) * (nz_cols - 1);
        let mm_df = nz_joint.saturating_sub(nz_rows).saturating_sub(nz_cols).saturating_add(1);
        raw_df.max(mm_df)
    };
    let mm_bias = (df_eff as f64) / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm_bias).max(0.0);

    // Binary ROC AUC when target is binary (tgt_bins == 2).
    let auc = if tgt_bins == 2 {
        let mut n0 = 0u64;
        let mut n1 = 0u64;
        let mut concordant = 0.0f64;
        let mut ties = 0.0f64;
        // Count via histogram over ordered discrete observable bins.
        let mut cum0 = 0u64;
        for i in 0..obs_bins {
            let c0 = joint[i * 2] as u64;
            let c1 = joint[i * 2 + 1] as u64;
            concordant += (c1 as f64) * (cum0 as f64);
            ties += (c1 as f64) * (c0 as f64);
            cum0 += c0;
            n0 += c0;
            n1 += c1;
        }
        if n0 == 0 || n1 == 0 {
            Some(0.5)
        } else {
            Some((concordant + 0.5 * ties) / ((n0 as f64) * (n1 as f64)))
        }
    } else {
        None
    };

    // Standardized Z-score: exact signed Z for 2x2 table, else Wilson--Hilferty / normal chi2 Z.
    let z_score = if nz_rows <= 1 || nz_cols <= 1 {
        0.0
    } else if obs_bins == 2 && tgt_bins == 2 {
        let n00 = joint[0] as f64;
        let n01 = joint[1] as f64;
        let n10 = joint[2] as f64;
        let n11 = joint[3] as f64;
        let r0 = n00 + n01;
        let r1 = n10 + n11;
        let c0 = n00 + n10;
        let c1 = n01 + n11;
        let denom = (r0 * r1 * c0 * c1).sqrt();
        if denom == 0.0 {
            0.0
        } else {
            (n00 * n11 - n01 * n10) * nf.sqrt() / denom
        }
    } else {
        let df = ((nz_rows - 1) * (nz_cols - 1)) as f64;
        (chi2 - df) / (2.0 * df).sqrt()
    };

    LeakageMetric {
        mi_raw_bits: mi_raw,
        mi_bc_bits: mi_bc,
        auc,
        z_score,
        n,
        obs_states: nz_rows,
        tgt_states: nz_cols,
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
    pub n: usize,
}

/// Ordinary least squares linear regression `y = slope * x + intercept` with 95% confidence interval.
#[must_use]
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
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
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (slope * x + intercept);
        sse += r * r;
    }
    let se_slope = (sse / ((n - 2) as f64) / sxx).sqrt();
    let t95 = 1.96;
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    OlsFit {
        slope,
        intercept,
        ci95_low: slope - t95 * se_slope,
        ci95_high: slope + t95 * se_slope,
        r2,
        n,
    }
}
