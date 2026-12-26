//! Deterministic SplitMix64 PRNG, exact modular arithmetic, and statistics utilities.

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn next_f64_unit(&mut self) -> f64 {
        let bits = self.next_u64() >> 11;
        (bits as f64) * (1.0 / ((1u64 << 53) as f64))
    }

    pub fn next_normal(&mut self) -> f64 {
        let u1 = self.next_f64_unit().max(1e-15);
        let u2 = self.next_f64_unit();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let a = a % m;
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(m);
    let mut new_r: i128 = i128::from(a);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += i128::from(m);
    }
    Some(t as u64)
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    // Deterministic bases for all 64-bit integers.
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &BASES {
        let a_mod = a % n;
        if a_mod == 0 {
            continue;
        }
        let mut x = mod_pow(a_mod, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

pub fn random_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((3..=62).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if is_prime(cand) {
            return cand;
        }
    }
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub slope_ci_lo: f64,
    pub slope_ci_hi: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    assert!(n >= 2 && n == ys.len());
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
        let resid = ys[i] - (intercept + slope * xs[i]);
        sse += resid * resid;
    }
    let r2 = if syy > 0.0 { (1.0 - sse / syy).clamp(0.0, 1.0) } else { 1.0 };
    let se_slope = if n > 2 && sxx > 0.0 {
        ((sse / (nf - 2.0)) / sxx).sqrt()
    } else {
        0.0
    };
    let z = 1.96;
    OlsFit {
        slope,
        intercept,
        r2,
        slope_ci_lo: slope - z * se_slope,
        slope_ci_hi: slope + z * se_slope,
    }
}

pub fn mean_std(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (0.0, 0.0);
    }
    let n = vals.len() as f64;
    let mean = vals.iter().sum::<f64>() / n;
    let var = if vals.len() > 1 {
        vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0)
    } else {
        0.0
    };
    (mean, var.sqrt())
}

pub fn welch_z(a: &[f64], b: &[f64]) -> f64 {
    let (ma, sa) = mean_std(a);
    let (mb, sb) = mean_std(b);
    let denom = ((sa * sa) / (a.len() as f64) + (sb * sb) / (b.len() as f64)).sqrt();
    if denom == 0.0 {
        0.0
    } else {
        (ma - mb) / denom
    }
}

/// Exact ROC-AUC via Mann-Whitney U statistic with tie averaging.
pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let n = scores.len();
    assert_eq!(n, labels.len());
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut n_pos = 0usize;
    let mut n_neg = 0usize;
    for &(_, lbl) in &pairs {
        if lbl {
            n_pos += 1;
        } else {
            n_neg += 1;
        }
    }
    if n_pos == 0 || n_neg == 0 {
        return 0.5;
    }

    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < n {
        let mut j = i + 1;
        while j < n && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        // 1-indexed average rank for ties in [i, j)
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for &(_, lbl) in &pairs[i..j] {
            if lbl {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let np = n_pos as f64;
    let nn = n_neg as f64;
    (rank_sum_pos - np * (np + 1.0) / 2.0) / (np * nn)
}

/// Miller-Madow bias-corrected mutual information (in bits) on a Bx x By contingency table.
pub fn mutual_info_bc(bx: usize, by: usize, x_bins: &[usize], y_bins: &[usize]) -> (f64, f64) {
    let n = x_bins.len();
    assert_eq!(n, y_bins.len());
    if n == 0 {
        return (0.0, 0.0);
    }
    let mut joint = vec![0usize; bx * by];
    let mut mx = vec![0usize; bx];
    let mut my = vec![0usize; by];
    for (&x, &y) in x_bins.iter().zip(y_bins.iter()) {
        let xi = x.min(bx - 1);
        let yi = y.min(by - 1);
        joint[xi * by + yi] += 1;
        mx[xi] += 1;
        my[yi] += 1;
    }
    let nf = n as f64;
    let mut mi_raw = 0.0f64;
    for xi in 0..bx {
        for yi in 0..by {
            let c = joint[xi * by + yi];
            if c > 0 {
                let pxy = (c as f64) / nf;
                let px = (mx[xi] as f64) / nf;
                let py = (my[yi] as f64) / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let mm_bias = (((bx - 1) * (by - 1)) as f64) / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm_bias).max(0.0);
    (mi_raw, mi_bc)
}
