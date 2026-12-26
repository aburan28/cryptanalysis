#![forbid(unsafe_code)]

use crate::prng::SplitMix64;

#[derive(Clone, Debug)]
pub struct TwoSampleStats {
    pub n_a: usize,
    pub n_b: usize,
    pub mean_a: f64,
    pub std_a: f64,
    pub mean_b: f64,
    pub std_b: f64,
    pub diff: f64,
    pub welch_t: f64,
    pub welch_df: f64,
    pub welch_p: f64,
    pub auc_raw: f64,
    pub auc_two_sided: f64,
    pub perm_p: f64,
    /// Exact 80%-power two-sided alpha=0.01 Minimum Detectable Effect in raw metric units.
    pub mde_80_alpha01: f64,
}

pub fn mean_std(xs: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let m = xs.iter().sum::<f64>() / n;
    if xs.len() < 2 {
        return (m, 0.0);
    }
    let v = xs.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1.0);
    (m, v.sqrt())
}

/// Lanczos log-gamma accurate to ~1e-13 for positive x.
fn lgamma(x: f64) -> f64 {
    let coeffs = [
        76.180_091_729_471_46,
        -86.505_320_329_416_77,
        24.014_098_240_830_91,
        -1.231_739_572_450_155,
        0.001_208_650_973_866_179,
        -0.000_005_395_239_384_953,
    ];
    let mut y = x;
    let mut tmp = x + 5.5;
    tmp -= (x + 0.5) * tmp.ln();
    let mut ser = 1.000_000_000_190_015;
    for c in coeffs {
        y += 1.0;
        ser += c / y;
    }
    -tmp + (2.506_628_274_631_000_5 * ser / x).ln()
}

/// Continued fraction for regularized incomplete beta I_x(a, b) (Lentz method).
fn betacf(a: f64, b: f64, x: f64) -> f64 {
    let fpmin = 1e-300;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < fpmin {
        d = fpmin;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=200 {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < fpmin {
            d = fpmin;
        }
        c = 1.0 + aa / c;
        if c.abs() < fpmin {
            c = fpmin;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa2 = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa2 * d;
        if d.abs() < fpmin {
            d = fpmin;
        }
        c = 1.0 + aa2 / c;
        if c.abs() < fpmin {
            c = fpmin;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-13 {
            break;
        }
    }
    h
}

/// Regularized incomplete beta I_x(a, b).
fn reg_inc_beta(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (lgamma(a + b) - lgamma(a) - lgamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * betacf(a, b, x) / a
    } else {
        1.0 - bt * betacf(b, a, 1.0 - x) / b
    }
}

/// Exact two-sided Student-t p-value for |t| with df degrees of freedom.
pub fn student_t_two_sided_p(abs_t: f64, df: f64) -> f64 {
    if !abs_t.is_finite() || df <= 0.0 {
        return 1.0;
    }
    if abs_t == 0.0 {
        return 1.0;
    }
    let x = df / (df + abs_t * abs_t);
    reg_inc_beta(0.5 * df, 0.5, x).clamp(0.0, 1.0)
}

/// Compute Welch t, two-sided Student-t p, Mann-Whitney AUC, two-sided permutation p, and 80%-power MDE.
pub fn compare_two_samples(
    a: &[f64],
    b: &[f64],
    perm_reps: usize,
    rng: &mut SplitMix64,
) -> TwoSampleStats {
    let na = a.len();
    let nb = b.len();
    let (ma, sa) = mean_std(a);
    let (mb, sb) = mean_std(b);
    let diff = ma - mb;
    let va = sa * sa;
    let vb = sb * sb;
    let se2 = va / (na as f64) + vb / (nb as f64);
    let se = se2.sqrt();
    let (welch_t, welch_df, welch_p) = if se <= 1e-15 {
        if diff.abs() <= 1e-15 {
            (0.0, (na + nb - 2) as f64, 1.0)
        } else {
            (diff.signum() * 1e6, (na + nb - 2) as f64, 0.0)
        }
    } else {
        let t = diff / se;
        let num = se2 * se2;
        let den = (va / na as f64).powi(2) / ((na - 1) as f64)
            + (vb / nb as f64).powi(2) / ((nb - 1) as f64);
        let df = if den > 0.0 { num / den } else { (na + nb - 2) as f64 };
        (t, df, student_t_two_sided_p(t.abs(), df))
    };

    // Exact Mann-Whitney U -> AUC
    let mut wins = 0.0f64;
    for &xa in a {
        for &xb in b {
            if xa > xb {
                wins += 1.0;
            } else if (xa - xb).abs() <= 1e-15 {
                wins += 0.5;
            }
        }
    }
    let auc_raw = wins / ((na * nb) as f64);
    let auc_two_sided = auc_raw.max(1.0 - auc_raw);

    // Two-sided exact permutation test on difference of means
    let mut pooled = Vec::with_capacity(na + nb);
    pooled.extend_from_slice(a);
    pooled.extend_from_slice(b);
    let total_sum: f64 = pooled.iter().sum();
    let obs_abs = diff.abs();
    let mut ge_cnt = 0usize;
    for _ in 0..perm_reps {
        // Partial Fisher-Yates of size na
        for i in 0..na {
            let j = i + rng.gen_range_usize(na + nb - i);
            pooled.swap(i, j);
        }
        let sa_p: f64 = pooled[..na].iter().sum();
        let sb_p = total_sum - sa_p;
        let d_p = (sa_p / (na as f64) - sb_p / (nb as f64)).abs();
        if d_p >= obs_abs - 1e-15 {
            ge_cnt += 1;
        }
    }
    let perm_p = ((ge_cnt + 1) as f64) / ((perm_reps + 1) as f64);

    // Two-sided alpha=0.01 (z=2.5758), power=0.80 (z=0.8416) -> MDE = 3.4174 * SE
    let mde_80_alpha01 = (2.575829 + 0.841621) * se;

    TwoSampleStats {
        n_a: na,
        n_b: nb,
        mean_a: ma,
        std_a: sa,
        mean_b: mb,
        std_b: sb,
        diff,
        welch_t,
        welch_df,
        welch_p,
        auc_raw,
        auc_two_sided,
        perm_p,
        mde_80_alpha01,
    }
}

pub fn stats_to_json(s: &TwoSampleStats) -> String {
    format!(
        "{{\"n_a\":{},\"n_b\":{},\"mean_a\":{:.6},\"std_a\":{:.6},\"mean_b\":{:.6},\"std_b\":{:.6},\"diff\":{:.6},\"welch_t\":{:.6},\"welch_df\":{:.3},\"welch_p\":{:.12e},\"auc_raw\":{:.6},\"auc_two_sided\":{:.6},\"perm_p\":{:.6},\"mde_80_alpha01\":{:.6}}}",
        s.n_a,
        s.n_b,
        s.mean_a,
        s.std_a,
        s.mean_b,
        s.std_b,
        s.diff,
        s.welch_t,
        s.welch_df,
        s.welch_p,
        s.auc_raw,
        s.auc_two_sided,
        s.perm_p,
        s.mde_80_alpha01
    )
}
