//! Deterministic SplitMix64 PRNG, exact modular arithmetic, primality,
//! factorization, multiplicative order, and statistical estimators.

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
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn gen_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        lo + self.gen_range(hi - lo + 1)
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(m)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    let a = a % m;
    let b = b % m;
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

#[inline]
pub fn neg_mod(a: u64, m: u64) -> u64 {
    let a = a % m;
    if a == 0 { 0 } else { m - a }
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod(res, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    res
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 || m <= 1 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (i128::from(m), i128::from(a));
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

pub fn legendre_u64(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

/// Tonelli-Shanks square root modulo odd prime p.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_u64(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_u64(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r)
}

/// Deterministic Miller-Rabin for all u64.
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
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a = a % n;
        if a == 0 {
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

/// Exact prime factorization of n > 0 (fast for n up to ~2^48).
pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    if n <= 1 {
        return out;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            out.push((d, e));
            if is_prime_u64(n) {
                out.push((n, 1));
                return out;
            }
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

/// Exact multiplicative order of `base` modulo prime `n_prime` (requires gcd(base, n_prime) = 1).
pub fn mult_order_mod_prime(base: u64, n_prime: u64) -> u64 {
    let base = base % n_prime;
    assert!(base != 0 && is_prime_u64(n_prime));
    let mut ord = n_prime - 1;
    let factors = factor_u64(ord);
    for (q, e) in factors {
        for _ in 0..e {
            if pow_mod(base, ord / q, n_prime) == 1 {
                ord /= q;
            } else {
                break;
            }
        }
    }
    // Exact verification
    assert_eq!(pow_mod(base, ord, n_prime), 1);
    for (q, _) in factor_u64(ord) {
        assert_ne!(pow_mod(base, ord / q, n_prime), 1);
    }
    ord
}

pub fn primes_up_to(limit: u64) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let lim = limit as usize;
    let mut is_p = vec![true; lim + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut i = 2usize;
    while i * i <= lim {
        if is_p[i] {
            let mut j = i * i;
            while j <= lim {
                is_p[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (2..=lim).filter(|&x| is_p[x]).map(|x| x as u64).collect()
}

/// Ordinary least squares linear regression y = intercept + slope * x with 95% CI.
#[derive(Clone, Debug)]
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
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = if sxx > 0.0 {
        ((sse / ((n - 2) as f64)) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = t_crit_95(n - 2);
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_low: slope - t_crit * se_slope,
        ci95_high: slope + t_crit * se_slope,
        n,
    }
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10 => 2.228,
        11 => 2.201,
        12 => 2.179,
        13 => 2.160,
        14 => 2.145,
        15 => 2.131,
        16..=20 => 2.101,
        21..=30 => 2.048,
        31..=60 => 2.009,
        _ => 1.960,
    }
}

/// Welch two-sample Z/t statistic for mean(a) - mean(b).
pub fn welch_z(a: &[f64], b: &[f64]) -> (f64, f64, f64) {
    let na = a.len() as f64;
    let nb = b.len() as f64;
    let ma = a.iter().sum::<f64>() / na;
    let mb = b.iter().sum::<f64>() / nb;
    let va = a.iter().map(|x| (x - ma) * (x - ma)).sum::<f64>() / (na - 1.0);
    let vb = b.iter().map(|x| (x - mb) * (x - mb)).sum::<f64>() / (nb - 1.0);
    let se = (va / na + vb / nb).sqrt();
    let z = if se > 0.0 { (ma - mb) / se } else { 0.0 };
    (ma, mb, z)
}

pub fn median_f64(vals: &[f64]) -> f64 {
    let mut v = vals.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    let n = v.len();
    if n.is_multiple_of(2) {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    } else {
        v[n / 2]
    }
}

/// Exact Mann-Whitney U / ROC AUC for binary labels (0/1) with continuous scores.
pub fn roc_auc(scores_and_labels: &[(f64, u8)]) -> f64 {
    let mut pairs = scores_and_labels.to_vec();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut n_pos = 0.0f64;
    let mut n_neg = 0.0f64;
    let mut rank_sum_pos = 0.0f64;
    let mut i = 0usize;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
        for &(_, lbl) in &pairs[i..j] {
            if lbl == 1 {
                n_pos += 1.0;
                rank_sum_pos += avg_rank;
            } else {
                n_neg += 1.0;
            }
        }
        i = j;
    }
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) * 0.5) / (n_pos * n_neg)
}

/// Miller-Madow bias-corrected mutual information (bits) between discrete X in 0..kx and Y in 0..ky.
pub fn mutual_info_bc(counts: &[Vec<u64>]) -> (f64, f64) {
    let kx = counts.len();
    let ky = counts[0].len();
    let mut total = 0u64;
    let mut px = vec![0u64; kx];
    let mut py = vec![0u64; ky];
    let mut nonzero_x = 0usize;
    let mut nonzero_y = 0usize;
    for x in 0..kx {
        for y in 0..ky {
            let c = counts[x][y];
            total += c;
            px[x] += c;
            py[y] += c;
        }
        if px[x] > 0 {
            nonzero_x += 1;
        }
    }
    for &cy in &py {
        if cy > 0 {
            nonzero_y += 1;
        }
    }
    if total == 0 {
        return (0.0, 0.0);
    }
    let nf = total as f64;
    let mut mi = 0.0f64;
    for x in 0..kx {
        for y in 0..ky {
            let c = counts[x][y];
            if c > 0 {
                let pxy = (c as f64) / nf;
                let px_f = (px[x] as f64) / nf;
                let py_f = (py[y] as f64) / nf;
                mi += pxy * (pxy / (px_f * py_f)).log2();
            }
        }
    }
    let df = nonzero_x.saturating_sub(1) * nonzero_y.saturating_sub(1);
    let bias = (df as f64) / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi - bias).max(0.0);
    (mi, mi_bc)
}
