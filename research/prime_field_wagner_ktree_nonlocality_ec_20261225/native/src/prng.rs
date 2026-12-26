#![forbid(unsafe_code)]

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

    pub fn next_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc: u64 = 1;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    // Deterministic bases for all u64
    let bases = [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022];
    for &a in &bases {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow(a % n, d, n);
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

pub fn next_prime_at_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << (bits - 1)) - 1;
    loop {
        let mut cand = (lo | (rng.next_u64() & mask)) | 1;
        for _ in 0..256 {
            if cand < (1u64 << bits) && is_prime_u64(cand) {
                return cand;
            }
            cand += 2;
        }
    }
}

pub fn first_prime_in_bit_range(bits: u32) -> u64 {
    let mut cand = (1u64 << (bits - 1)) + 1;
    while !is_prime_u64(cand) {
        cand += 2;
    }
    cand
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64 + 1;
    loop {
        let y = (x + n / x) >> 1;
        if y >= x {
            return x;
        }
        x = y;
    }
}

pub fn ols_slope_intercept_r2(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0, 0.0);
    }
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
    let r2 = if sxx > 0.0 && syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        0.0
    };
    (slope, intercept, r2)
}

pub fn binomial_z(hits: u64, n: u64, p0: f64) -> f64 {
    if n == 0 || p0 <= 0.0 || p0 >= 1.0 {
        return 0.0;
    }
    let nf = n as f64;
    let phat = (hits as f64) / nf;
    let se = (p0 * (1.0 - p0) / nf).sqrt();
    if se == 0.0 {
        0.0
    } else {
        (phat - p0) / se
    }
}

/// ROC AUC from (score, label) pairs using tie-averaged Mann-Whitney U.
pub fn roc_auc(samples: &[(f64, bool)]) -> f64 {
    let mut pos = Vec::new();
    let mut neg = Vec::new();
    for &(s, y) in samples {
        if y {
            pos.push(s);
        } else {
            neg.push(s);
        }
    }
    if pos.is_empty() || neg.is_empty() {
        return 0.5;
    }
    pos.sort_by(|a, b| a.total_cmp(b));
    neg.sort_by(|a, b| a.total_cmp(b));
    let mut wins = 0.0;
    let mut j_lt = 0usize;
    let mut j_le = 0usize;
    for &p in &pos {
        while j_lt < neg.len() && neg[j_lt] < p {
            j_lt += 1;
        }
        while j_le < neg.len() && neg[j_le] <= p {
            j_le += 1;
        }
        wins += (j_lt as f64) + 0.5 * ((j_le - j_lt) as f64);
    }
    wins / ((pos.len() as f64) * (neg.len() as f64))
}

/// Miller-Madow bias-corrected mutual information in bits for a contingency matrix `counts[kx][ky]`.
pub fn mi_miller_madow_bits(counts: &[Vec<u64>]) -> (f64, f64) {
    let kx = counts.len();
    let ky = if kx > 0 { counts[0].len() } else { 0 };
    let mut total = 0u64;
    let mut row_sums = vec![0u64; kx];
    let mut col_sums = vec![0u64; ky];
    let mut nonzero_xy = 0usize;
    for (i, row) in counts.iter().enumerate() {
        for (j, &c) in row.iter().enumerate() {
            if c > 0 {
                nonzero_xy += 1;
                total += c;
                row_sums[i] += c;
                col_sums[j] += c;
            }
        }
    }
    if total == 0 {
        return (0.0, 0.0);
    }
    let nf = total as f64;
    let mut mi = 0.0;
    for (i, row) in counts.iter().enumerate() {
        for (j, &c) in row.iter().enumerate() {
            if c > 0 {
                let pxy = (c as f64) / nf;
                let px = (row_sums[i] as f64) / nf;
                let py = (col_sums[j] as f64) / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let nz_x = row_sums.iter().filter(|&&c| c > 0).count();
    let nz_y = col_sums.iter().filter(|&&c| c > 0).count();
    let df = nonzero_xy as f64 - nz_x as f64 - nz_y as f64 + 1.0;
    let correction = (df / (2.0 * nf)) / std::f64::consts::LN_2;
    let mi_bc = (mi - correction).max(0.0);
    (mi, mi_bc)
}
