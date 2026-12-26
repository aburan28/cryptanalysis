//! Deterministic PRNG (splitmix64-v1), modular arithmetic, prime generation,
//! statistics (OLS, R^2, ROC AUC, Miller-Madow MI_bc), and SEEDS.json loader.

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
        debug_assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        lo + self.gen_range(hi - lo + 1)
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        (a - b) % m
    } else {
        m - ((b - a) % m)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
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
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn gen_prime_bits(rng: &mut SplitMix64, bits: u32, exclude: &[u64]) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = rng.gen_range_inclusive(lo, hi) | 1;
        if is_prime(cand) && !exclude.contains(&cand) {
            return cand;
        }
    }
}

pub fn ols_slope_r2(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx == 0.0 {
        return (0.0, my, 1.0);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let r2 = if syy == 0.0 {
        1.0
    } else {
        (sxy * sxy) / (sxx * syy)
    };
    (slope, intercept, r2)
}

pub fn roc_auc(scores: &[u64], labels: &[bool]) -> f64 {
    let mut pairs: Vec<(u64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by_key(|&(s, _)| s);
    let mut pos = 0u64;
    let mut neg = 0u64;
    for &(_, lab) in &pairs {
        if lab {
            pos += 1;
        } else {
            neg += 1;
        }
    }
    if pos == 0 || neg == 0 {
        return 0.5;
    }
    let mut rank_sum = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_tie = pairs[i..j].iter().filter(|&&(_, lab)| lab).count() as f64;
        rank_sum += pos_in_tie * avg_rank;
        i = j;
    }
    let u = rank_sum - (pos as f64) * ((pos + 1) as f64) / 2.0;
    u / ((pos as f64) * (neg as f64))
}

/// 8x8 binned Miller-Madow bias-corrected mutual information in bits.
pub fn mi_bc_bits_8x8(xs: &[u64], x_max: u64, ys: &[u64], y_max: u64) -> f64 {
    let n = xs.len();
    if n == 0 || x_max == 0 || y_max == 0 {
        return 0.0;
    }
    const B: usize = 8;
    let mut joint = [[0u64; B]; B];
    let mut marg_x = [0u64; B];
    let mut marg_y = [0u64; B];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let bx = (((x as u128) * (B as u128)) / (x_max as u128)).min((B - 1) as u128) as usize;
        let by = (((y as u128) * (B as u128)) / (y_max as u128)).min((B - 1) as u128) as usize;
        joint[bx][by] += 1;
        marg_x[bx] += 1;
        marg_y[by] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0f64;
    let mut nz_joint = 0usize;
    let mut nz_x = 0usize;
    let mut nz_y = 0usize;
    for bx in 0..B {
        if marg_x[bx] > 0 {
            nz_x += 1;
        }
        if marg_y[bx] > 0 {
            nz_y += 1;
        }
        for by in 0..B {
            let c = joint[bx][by];
            if c > 0 {
                nz_joint += 1;
                let pxy = (c as f64) / nf;
                let px = (marg_x[bx] as f64) / nf;
                let py = (marg_y[by] as f64) / nf;
                mi += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    // Miller-Madow correction in bits: (k_joint - k_x - k_y + 1) / (2 * N * ln 2)
    let df = (nz_joint as isize) - (nz_x as isize) - (nz_y as isize) + 1;
    let bias = (df as f64) / (2.0 * nf * std::f64::consts::LN_2);
    (mi - bias).max(0.0)
}

pub fn pearson_r_and_z(xs: &[u64], ys: &[u64]) -> (f64, f64) {
    let n = xs.len() as f64;
    if xs.len() < 4 {
        return (0.0, 0.0);
    }
    let mx = xs.iter().map(|&v| v as f64).sum::<f64>() / n;
    let my = ys.iter().map(|&v| v as f64).sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = (x as f64) - mx;
        let dy = (y as f64) - my;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if sxx <= 0.0 || syy <= 0.0 {
        return (0.0, 0.0);
    }
    let r = (sxy / (sxx * syy).sqrt()).clamp(-0.999_999, 0.999_999);
    let z = r * (n - 2.0).sqrt() / (1.0 - r * r).sqrt();
    (r, z)
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub panel1_fp_polys: u64,
    pub panel1_f2_cubes: u64,
    pub panel2_quad_cubic: u64,
    pub panel2_birthday_walk: u64,
    pub panel3a_small_curves: u64,
    pub panel3a_rand_perms: u64,
    pub panel3b_cold_curves: u64,
    pub panel3b_cold_targets: u64,
    pub panel4_pollard_rho: u64,
}

fn extract_u64_field(json: &str, key: &str) -> u64 {
    let needle = format!("\"{}\"", key);
    let pos = json
        .find(&needle)
        .unwrap_or_else(|| panic!("missing key {} in SEEDS.json", key));
    let rest = &json[pos + needle.len()..];
    let colon = rest.find(':').expect("missing colon in SEEDS.json");
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .unwrap_or_else(|_| panic!("failed to parse u64 for {}", key))
}

impl SeedsConfig {
    pub fn from_json(json: &str) -> Self {
        Self {
            panel1_fp_polys: extract_u64_field(json, "panel1_fp_polys"),
            panel1_f2_cubes: extract_u64_field(json, "panel1_f2_cubes"),
            panel2_quad_cubic: extract_u64_field(json, "panel2_quad_cubic"),
            panel2_birthday_walk: extract_u64_field(json, "panel2_birthday_walk"),
            panel3a_small_curves: extract_u64_field(json, "panel3a_small_curves"),
            panel3a_rand_perms: extract_u64_field(json, "panel3a_rand_perms"),
            panel3b_cold_curves: extract_u64_field(json, "panel3b_cold_curves"),
            panel3b_cold_targets: extract_u64_field(json, "panel3b_cold_targets"),
            panel4_pollard_rho: extract_u64_field(json, "panel4_pollard_rho"),
        }
    }
}
