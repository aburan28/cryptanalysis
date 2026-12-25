#![forbid(unsafe_code)]

//! Statistical estimators: exact discrete Mutual Information (in bits),
//! deterministic permutation null Z-score, and OLS linear regression.

use crate::field::Rng;

#[derive(Clone, Debug)]
pub struct MiPermResult {
    pub mi_bits: f64,
    pub null_mean_bits: f64,
    pub null_std_bits: f64,
    pub z_score: f64,
    pub n_samples: usize,
}

/// Exact empirical Mutual Information I(X; Y) in bits for discrete labels
/// x in 0..nx and y in 0..ny.
pub fn mutual_information_bits(xs: &[usize], nx: usize, ys: &[usize], ny: usize) -> f64 {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    if n == 0 || nx == 0 || ny == 0 {
        return 0.0;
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
    let mut mi = 0.0f64;
    for i in 0..nx {
        if px[i] == 0 {
            continue;
        }
        for j in 0..ny {
            let c = joint[i * ny + j];
            if c == 0 {
                continue;
            }
            let pxy = c as f64 / nf;
            let pxi = px[i] as f64 / nf;
            let pyj = py[j] as f64 / nf;
            mi += pxy * (pxy / (pxi * pyj)).log2();
        }
    }
    mi.max(0.0)
}

/// Empirical MI with `n_perms` deterministic Fisher-Yates permutations of `ys`.
pub fn mi_with_permutation_null(
    xs: &[usize],
    nx: usize,
    ys: &[usize],
    ny: usize,
    n_perms: usize,
    seed: u64,
) -> MiPermResult {
    let mi_bits = mutual_information_bits(xs, nx, ys, ny);
    let mut rng = Rng::new(seed);
    let mut y_perm = ys.to_vec();
    let mut vals = Vec::with_capacity(n_perms);
    for _ in 0..n_perms {
        for i in (1..y_perm.len()).rev() {
            let j = rng.gen_range((i + 1) as u64) as usize;
            y_perm.swap(i, j);
        }
        vals.push(mutual_information_bits(xs, nx, &y_perm, ny));
    }
    let mean = if vals.is_empty() {
        0.0
    } else {
        vals.iter().sum::<f64>() / vals.len() as f64
    };
    let var = if vals.len() <= 1 {
        0.0
    } else {
        vals.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / (vals.len() - 1) as f64
    };
    let std = var.sqrt();
    let z = if std > 1e-12 {
        (mi_bits - mean) / std
    } else if (mi_bits - mean).abs() < 1e-12 {
        0.0
    } else {
        (mi_bits - mean) / 1e-12
    };
    MiPermResult {
        mi_bits,
        null_mean_bits: mean,
        null_std_bits: std,
        z_score: z,
        n_samples: xs.len(),
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
}

/// Ordinary least squares linear fit y = slope * x + intercept.
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let ss_res: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| {
            let e = y - (slope * x + intercept);
            e * e
        })
        .sum();
    let r2 = if syy > 0.0 {
        (1.0 - ss_res / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    OlsFit {
        slope,
        intercept,
        r2,
    }
}
