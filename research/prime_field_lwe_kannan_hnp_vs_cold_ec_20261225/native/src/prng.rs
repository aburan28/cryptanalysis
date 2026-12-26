#![forbid(unsafe_code)]

/// Deterministic SplitMix64 PRNG matching SEEDS.json (`splitmix64-v1`).
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform integer in [0, bound).
    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    /// Uniform integer in [lo, hi] inclusive.
    pub fn next_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        lo + self.next_range(hi - lo + 1)
    }

    /// Uniform signed integer in [-bound, bound] inclusive.
    pub fn next_signed(&mut self, bound: i64) -> i64 {
        assert!(bound >= 0);
        let span = (2 * bound as u64) + 1;
        (self.next_range(span) as i64) - bound
    }
}

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

/// Extended Euclidean modular inverse of a mod m, returning None if gcd(a, m) != 1.
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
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
        t += m as i128;
    }
    Some(t as u64)
}

/// Centered representative of `x mod m` in `[-(m-1)/2, m/2]`.
pub fn center_mod(x: u64, m: u64) -> i64 {
    let r = x % m;
    let half = m / 2;
    if r <= half {
        r as i64
    } else {
        (r as i64) - (m as i64)
    }
}

/// Deterministic Miller-Rabin primality test exact for all u64.
pub fn is_prime_u64(n: u64) -> bool {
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
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

/// Sample a random b-bit prime in (2^{b-1}, 2^b).
pub fn sample_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((4..=62).contains(&bits));
    let lo = 1u64 << (bits - 1);
    let mask = (1u64 << bits) - 1;
    loop {
        let cand = (rng.next_u64() & mask) | lo | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Ordinary least squares linear regression: returns (slope, intercept, se_slope).
pub fn ols_slope(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n < 2 {
        return (0.0, 0.0, 0.0);
    }
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0f64;
    let mut sxy = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        sxx += dx * dx;
        sxy += dx * (y - my);
    }
    if sxx <= 1e-18 {
        return (0.0, my, 0.0);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0f64;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let se = if n > 2 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    (slope, intercept, se)
}

/// Exact Mann-Whitney U / ROC AUC for binary labels (false = 0, true = 1).
pub fn compute_auc(scores_and_labels: &[(f64, bool)]) -> f64 {
    let mut items: Vec<(f64, bool)> = scores_and_labels.to_vec();
    items.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = items.iter().filter(|x| x.1).count() as f64;
    let n_neg = (items.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < items.len() {
        let mut j = i + 1;
        while j < items.len() && (items[j].0 - items[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &items[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    let u = rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0;
    u / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information (in bits) between discrete bins in [0, k).
pub fn compute_mi_bc_bits(pairs: &[(usize, usize)], k_bins: usize) -> f64 {
    let n = pairs.len();
    if n == 0 || k_bins == 0 {
        return 0.0;
    }
    let mut joint = vec![0usize; k_bins * k_bins];
    let mut px = vec![0usize; k_bins];
    let mut py = vec![0usize; k_bins];
    for &(x, y) in pairs {
        let xb = x.min(k_bins - 1);
        let yb = y.min(k_bins - 1);
        joint[xb * k_bins + yb] += 1;
        px[xb] += 1;
        py[yb] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    let mut nz_joint = 0usize;
    for i in 0..k_bins {
        if px[i] == 0 {
            continue;
        }
        for j in 0..k_bins {
            let c = joint[i * k_bins + j];
            if c == 0 {
                continue;
            }
            nz_joint += 1;
            let p_xy = (c as f64) / nf;
            let p_x = (px[i] as f64) / nf;
            let p_y = (py[j] as f64) / nf;
            mi += p_xy * (p_xy / (p_x * p_y)).log2();
        }
    }
    let nz_x = px.iter().filter(|&&c| c > 0).count();
    let nz_y = py.iter().filter(|&&c| c > 0).count();
    let df = nz_joint as isize - nz_x as isize - nz_y as isize + 1;
    let mm_bias = if df > 0 {
        (df as f64) / (2.0 * nf * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (mi - mm_bias).max(0.0)
}

/// Extract a u64 JSON field by exact key `"key": 12345` from SEEDS.json.
pub fn parse_json_u64(text: &str, key: &str) -> u64 {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing JSON key {key}"));
    let after = &text[pos + needle.len()..];
    let colon = after.find(':').expect("missing colon");
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .unwrap_or_else(|e| panic!("failed parsing u64 for {key}: {e}"))
}

/// Extract a u32 array JSON field `"key": [12, 14, ...]` from SEEDS.json.
pub fn parse_json_u32_vec(text: &str, key: &str) -> Vec<u32> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing JSON key {key}"));
    let after = &text[pos + needle.len()..];
    let lb = after.find('[').expect("missing [");
    let rb = after[lb + 1..].find(']').expect("missing ]");
    let inner = &after[lb + 1..lb + 1 + rb];
    inner
        .split(',')
        .map(|s| s.trim().parse::<u32>().expect("u32 element"))
        .collect()
}

/// Extract an f64 array JSON field `"key": [0.10, 0.25, ...]` from SEEDS.json.
pub fn parse_json_f64_vec(text: &str, key: &str) -> Vec<f64> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .unwrap_or_else(|| panic!("missing JSON key {key}"));
    let after = &text[pos + needle.len()..];
    let lb = after.find('[').expect("missing [");
    let rb = after[lb + 1..].find(']').expect("missing ]");
    let inner = &after[lb + 1..lb + 1 + rb];
    inner
        .split(',')
        .map(|s| s.trim().parse::<f64>().expect("f64 element"))
        .collect()
}
