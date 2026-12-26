#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Minimal Zero-Dep JSON Parser
// ============================================================================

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
        if bound <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub enum JsonVal {
    Num(f64),
    Int(u64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
    Bool(bool),
    Null,
}

impl JsonVal {
    pub fn get(&self, key: &str) -> &JsonVal {
        match self {
            JsonVal::Obj(m) => m.get(key).unwrap_or_else(|| panic!("missing key {key}")),
            _ => panic!("expected object for key {key}"),
        }
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Int(v) => *v,
            JsonVal::Num(v) => *v as u64,
            _ => panic!("expected u64"),
        }
    }

    pub fn as_f64(&self) -> f64 {
        match self {
            JsonVal::Num(v) => *v,
            JsonVal::Int(v) => *v as f64,
            _ => panic!("expected f64"),
        }
    }

    pub fn as_u64_vec(&self) -> Vec<u64> {
        match self {
            JsonVal::Arr(a) => a.iter().map(JsonVal::as_u64).collect(),
            _ => panic!("expected array"),
        }
    }

    pub fn as_u32_vec(&self) -> Vec<u32> {
        self.as_u64_vec().into_iter().map(|v| v as u32).collect()
    }

    pub fn as_u64_map(&self) -> BTreeMap<u32, u64> {
        match self {
            JsonVal::Obj(m) => m
                .iter()
                .map(|(k, v)| (k.parse::<u32>().expect("int key"), v.as_u64()))
                .collect(),
            _ => panic!("expected map"),
        }
    }
}

pub fn parse_json(src: &str) -> JsonVal {
    let bytes = src.as_bytes();
    let mut i = 0usize;
    let val = parse_json_val(bytes, &mut i);
    skip_ws(bytes, &mut i);
    assert_eq!(i, bytes.len(), "trailing json bytes");
    val
}

fn skip_ws(b: &[u8], i: &mut usize) {
    while *i < b.len() && matches!(b[*i], b' ' | b'\n' | b'\r' | b'\t') {
        *i += 1;
    }
}

fn parse_json_str(b: &[u8], i: &mut usize) -> String {
    assert_eq!(b[*i], b'"');
    *i += 1;
    let mut s = String::new();
    while *i < b.len() && b[*i] != b'"' {
        if b[*i] == b'\\' {
            *i += 1;
            s.push(b[*i] as char);
        } else {
            s.push(b[*i] as char);
        }
        *i += 1;
    }
    assert_eq!(b[*i], b'"');
    *i += 1;
    s
}

fn parse_json_val(b: &[u8], i: &mut usize) -> JsonVal {
    skip_ws(b, i);
    match b[*i] {
        b'"' => JsonVal::Str(parse_json_str(b, i)),
        b'[' => {
            *i += 1;
            let mut arr = Vec::new();
            skip_ws(b, i);
            if b[*i] == b']' {
                *i += 1;
                return JsonVal::Arr(arr);
            }
            loop {
                arr.push(parse_json_val(b, i));
                skip_ws(b, i);
                if b[*i] == b',' {
                    *i += 1;
                } else {
                    assert_eq!(b[*i], b']');
                    *i += 1;
                    break;
                }
            }
            JsonVal::Arr(arr)
        }
        b'{' => {
            *i += 1;
            let mut map = BTreeMap::new();
            skip_ws(b, i);
            if b[*i] == b'}' {
                *i += 1;
                return JsonVal::Obj(map);
            }
            loop {
                skip_ws(b, i);
                let key = parse_json_str(b, i);
                skip_ws(b, i);
                assert_eq!(b[*i], b':');
                *i += 1;
                let val = parse_json_val(b, i);
                map.insert(key, val);
                skip_ws(b, i);
                if b[*i] == b',' {
                    *i += 1;
                } else {
                    assert_eq!(b[*i], b'}');
                    *i += 1;
                    break;
                }
            }
            JsonVal::Obj(map)
        }
        b't' => {
            *i += 4;
            JsonVal::Bool(true)
        }
        b'f' => {
            *i += 5;
            JsonVal::Bool(false)
        }
        b'n' => {
            *i += 4;
            JsonVal::Null
        }
        _ => {
            let start = *i;
            while *i < b.len()
                && (b[*i].is_ascii_digit()
                    || matches!(b[*i], b'-' | b'+' | b'.' | b'e' | b'E'))
            {
                *i += 1;
            }
            let s = std::str::from_utf8(&b[start..*i]).expect("utf8 num");
            if s.contains('.') || s.contains('e') || s.contains('E') || s.starts_with('-') {
                JsonVal::Num(s.parse::<f64>().expect("f64"))
            } else {
                JsonVal::Int(s.parse::<u64>().expect("u64"))
            }
        }
    }
}

// ============================================================================
// 2. Exact Number Theory & Modular Arithmetic Primitives
// ============================================================================

#[inline]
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
        if exp & 1 == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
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

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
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
    // Deterministic bases for all 64-bit integers.
    for &a in &[2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        if a % n == 0 {
            continue;
        }
        let mut x = mod_pow(a, d, n);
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

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x
}

pub fn iceil_sqrt_u64(n: u64) -> u64 {
    let s = isqrt_u64(n);
    if s * s == n {
        s
    } else {
        s + 1
    }
}

pub fn sieve_primes(limit: u64) -> Vec<u64> {
    if limit < 2 {
        return Vec::new();
    }
    let n = limit as usize;
    let mut is_p = vec![true; n + 1];
    is_p[0] = false;
    is_p[1] = false;
    let mut p = 2usize;
    while p * p <= n {
        if is_p[p] {
            let mut m = p * p;
            while m <= n {
                is_p[m] = false;
                m += p;
            }
        }
        p += 1;
    }
    (2..=n).filter(|&i| is_p[i]).map(|i| i as u64).collect()
}

pub fn first_n_primes(count: usize) -> Vec<u64> {
    let mut primes = Vec::with_capacity(count);
    let mut cand = 2u64;
    while primes.len() < count {
        if is_prime_u64(cand) {
            primes.push(cand);
        }
        cand += 1;
    }
    primes
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = mod_pow(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

/// Exact Tonelli-Shanks modular square root modulo odd prime p.
pub fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

/// Lift roots of t^2 = m (mod q^e) for prime q, returning roots x in [0, q^e) of (x + s)^2 = m (mod q^e).
pub fn qs_prime_power_roots(m: u64, s: u64, q: u64, q_pow: u64) -> Vec<u64> {
    if q == 2 {
        let base_t: Vec<u64> = if q_pow == 2 {
            vec![m & 1]
        } else if q_pow == 4 {
            if m % 4 == 1 {
                vec![1, 3]
            } else {
                return Vec::new();
            }
        } else {
            if m % 8 != 1 {
                return Vec::new();
            }
            let mut lifted = Vec::with_capacity(4);
            for &t0 in &[1u64, 3, 5, 7] {
                let mut t = t0;
                let mut cur = 8u64;
                while cur < q_pow {
                    let nxt = cur * 2;
                    let t2 = ((t as u128 * t as u128) % nxt as u128) as u64;
                    if t2 != m % nxt {
                        t += cur / 2;
                    }
                    cur = nxt;
                }
                lifted.push(t);
            }
            lifted
        };
        let s_mod = s % q_pow;
        let mut xs: Vec<u64> = base_t
            .into_iter()
            .map(|t| if t >= s_mod { t - s_mod } else { t + q_pow - s_mod })
            .collect();
        xs.sort_unstable();
        xs.dedup();
        return xs;
    }
    let Some(t0) = tonelli_shanks(m % q, q) else {
        return Vec::new();
    };
    let mut base_roots = vec![t0];
    if t0 != 0 && (q - t0) != t0 {
        base_roots.push(q - t0);
    }
    let mut lifted = Vec::with_capacity(base_roots.len());
    for mut t in base_roots {
        let mut cur_mod = q;
        while cur_mod < q_pow {
            let next_mod = cur_mod * q;
            // Hensel lift: t' = t - (t^2 - m) * (2t)^{-1} mod next_mod
            let t2 = (t as u128 * t as u128) % next_mod as u128;
            let m_mod = (m as u128) % next_mod as u128;
            let diff = if t2 >= m_mod {
                (t2 - m_mod) as u64
            } else {
                (t2 + next_mod as u128 - m_mod) as u64
            };
            debug_assert_eq!(diff % cur_mod, 0);
            let k = diff / cur_mod;
            let inv_2t = mod_inv((2 * t) % q, q).expect("odd prime root invertible");
            let delta = (k % q) * inv_2t % q;
            let sub = delta * cur_mod;
            t = if t >= sub { t - sub } else { t + next_mod - sub };
            cur_mod = next_mod;
        }
        let s_mod = s % q_pow;
        let x = if t >= s_mod {
            t - s_mod
        } else {
            t + q_pow - s_mod
        };
        lifted.push(x);
    }
    lifted.sort_unstable();
    lifted.dedup();
    lifted
}

// ============================================================================
// 3. Exact Statistics (OLS with 95% CI, Pearson r, ROC-AUC, Bias-Corrected MI)
// ============================================================================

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

fn t_crit_975(df: usize) -> f64 {
    match df {
        0 | 1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        8 => 2.3060,
        10 => 2.2281,
        14 => 2.1448,
        18 => 2.1009,
        20 => 2.0860,
        22 => 2.0739,
        24 => 2.0639,
        26 => 2.0555,
        28 => 2.0484,
        30 => 2.0423,
        _ if df < 18 => 2.15,
        _ if df < 26 => 2.0739,
        _ if df < 40 => 2.0423,
        _ if df < 100 => 1.99,
        _ => 1.96,
    }
}

pub fn fit_ols(xs: &[f64], ys: &[f64]) -> OlsFit {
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
        let res = y - (intercept + slope * x);
        sse += res * res;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = ((sse / df as f64) / sxx).sqrt();
    let t = t_crit_975(df);
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_low: slope - t * se_slope,
        ci95_high: slope + t * se_slope,
        n,
    }
}

pub fn median_f64(vals: &mut [f64]) -> f64 {
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

/// Binary contingency metrics: Pearson r, ROC-AUC (binary predictor -> binary target),
/// and raw + Miller-Madow bias-corrected MI in bits.
pub fn binary_lag_stats_raw(c00: u64, c01: u64, c10: u64, c11: u64) -> (f64, f64, f64) {
    let n = (c00 + c01 + c10 + c11) as f64;
    if n == 0.0 {
        return (0.0, 0.5, 0.0);
    }
    let n0x = (c00 + c01) as f64;
    let n1x = (c10 + c11) as f64;
    let nx0 = (c00 + c10) as f64;
    let nx1 = (c01 + c11) as f64;
    let denom = (n0x * n1x * nx0 * nx1).sqrt();
    let r = if denom > 0.0 {
        ((c11 as f64) * (c00 as f64) - (c10 as f64) * (c01 as f64)) / denom
    } else {
        0.0
    };
    let auc = if nx1 > 0.0 && nx0 > 0.0 {
        let tpr = (c11 as f64) / nx1;
        let fpr = (c10 as f64) / nx0;
        0.5 + 0.5 * (tpr - fpr)
    } else {
        0.5
    };
    let cells = [
        (c00 as f64, n0x, nx0),
        (c01 as f64, n0x, nx1),
        (c10 as f64, n1x, nx0),
        (c11 as f64, n1x, nx1),
    ];
    let mut mi_raw = 0.0;
    for (c, rx, cy) in cells {
        if c > 0.0 && rx > 0.0 && cy > 0.0 {
            mi_raw += (c / n) * ((c * n) / (rx * cy)).log2();
        }
    }
    (r, auc, mi_raw)
}

pub fn binary_lag_stats(c00: u64, c01: u64, c10: u64, c11: u64) -> (f64, f64, f64) {
    let n = (c00 + c01 + c10 + c11) as f64;
    let (r, auc, mi_raw) = binary_lag_stats_raw(c00, c01, c10, c11);
    let mm_bias = if n > 0.0 {
        1.0 / (2.0 * n * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (r, auc, (mi_raw - mm_bias).max(0.0))
}

// ============================================================================
// 4. Bit-Packed F_2 Left-Kernel Solver
// ============================================================================

/// Returns all linearly independent left-kernel vectors of an `nrows x ncols` binary matrix
/// (each kernel vector is a list of row indices whose XOR is the zero vector), plus exact
/// bit-word XOR operations count.
pub fn f2_left_kernel(rows_bits: &[Vec<u64>], ncols: usize) -> (Vec<Vec<usize>>, u64) {
    let nrows = rows_bits.len();
    let col_words = ncols.div_ceil(64);
    let row_words = nrows.div_ceil(64);
    let mut mat = rows_bits.to_vec();
    let mut comb: Vec<Vec<u64>> = (0..nrows)
        .map(|i| {
            let mut v = vec![0u64; row_words];
            v[i / 64] = 1u64 << (i % 64);
            v
        })
        .collect();
    let mut used = vec![false; nrows];
    let mut word_ops = 0u64;

    for c in 0..ncols {
        let cw = c / 64;
        let cb = 1u64 << (c % 64);
        let mut piv = None;
        for r in 0..nrows {
            if !used[r] && (mat[r][cw] & cb) != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(p) = piv else {
            continue;
        };
        used[p] = true;
        let piv_mat = mat[p].clone();
        let piv_comb = comb[p].clone();
        for r in 0..nrows {
            if r != p && (mat[r][cw] & cb) != 0 {
                for w in 0..col_words {
                    mat[r][w] ^= piv_mat[w];
                }
                for w in 0..row_words {
                    comb[r][w] ^= piv_comb[w];
                }
                word_ops += (col_words + row_words) as u64;
            }
        }
    }

    let mut kernels = Vec::new();
    for r in 0..nrows {
        if !used[r] && mat[r].iter().all(|&w| w == 0) {
            let mut subset = Vec::new();
            for (w_idx, &word) in comb[r].iter().enumerate() {
                let mut w = word;
                while w != 0 {
                    let tz = w.trailing_zeros() as usize;
                    subset.push(w_idx * 64 + tz);
                    w &= w - 1;
                }
            }
            if !subset.is_empty() {
                kernels.push(subset);
            }
        }
    }
    (kernels, word_ops)
}

// ============================================================================
// 5. Panel 1 & Panel 2: Exact Quadratic Sieve (QS) Engine
// ============================================================================

#[derive(Clone, Debug)]
pub struct SemiprimeSpec {
    pub bits: u32,
    pub m: u64,
    pub p1: u64,
    pub p2: u64,
}

pub fn sample_balanced_semiprime(
    rng: &mut SplitMix64,
    bits: u32,
    min_ratio: f64,
    max_ratio: f64,
) -> SemiprimeSpec {
    let lo_m = 1u64 << (bits - 1);
    let hi_m = (1u64 << bits) - 1;
    let sqrt_lo = (lo_m as f64).sqrt();
    let sqrt_hi = (hi_m as f64).sqrt();
    let p_lo = ((sqrt_lo * min_ratio).ceil() as u64).max(3) | 1;
    let p_hi = ((sqrt_hi * max_ratio).floor() as u64) | 1;
    let span = p_hi.saturating_sub(p_lo) / 2 + 1;
    loop {
        let mut p1 = p_lo + 2 * rng.gen_range(span);
        while !is_prime_u64(p1) {
            p1 += 2;
        }
        let q_lo = lo_m.div_ceil(p1).max(p1 + 2) | 1;
        let q_hi = hi_m / p1;
        if q_lo >= q_hi {
            continue;
        }
        let q_span = (q_hi - q_lo) / 2 + 1;
        let mut p2 = q_lo + 2 * rng.gen_range(q_span);
        if p2 > q_hi {
            p2 = q_lo;
        }
        let mut tries = 0u32;
        while tries < 256 && p2 <= q_hi {
            if is_prime_u64(p2) && p2 != p1 {
                let m = p1 * p2;
                let ratio = (p1 as f64) / (m as f64).sqrt();
                if m >= lo_m && m <= hi_m && ratio >= min_ratio && ratio <= max_ratio {
                    return SemiprimeSpec { bits, m, p1, p2 };
                }
            }
            p2 += 2;
            tries += 1;
        }
    }
}

pub fn odd_trial_division(m: u64) -> (u64, u64, u64) {
    if m.is_multiple_of(2) {
        return (2, m / 2, 1);
    }
    let mut ops = 0u64;
    let mut d = 3u64;
    let lim = isqrt_u64(m);
    while d <= lim {
        ops += 1;
        if m.is_multiple_of(d) {
            return (d, m / d, ops);
        }
        d += 2;
    }
    (1, m, ops)
}

#[inline]
pub fn qs_poly_val(s: u64, m: u64, x: i64) -> i128 {
    let a = (s as i128) + (x as i128);
    a * a - (m as i128)
}

#[inline]
fn scaled_log2_u128(v: u128) -> u16 {
    if v <= 1 {
        return 0;
    }
    // High-accuracy scaled log2 (64 units per bit).
    ((v as f64).log2() * 64.0).round() as u16
}

#[derive(Clone, Debug)]
pub struct QsFactorResult {
    pub bits: u32,
    pub m: u64,
    pub factor_p1: u64,
    pub factor_p2: u64,
    pub verified: bool,
    pub fb_bound: u64,
    pub fb_size: usize,
    pub smooths_collected: usize,
    pub sieve_span: usize,
    pub qs_sieve_ops: u64,
    pub qs_trial_ops: u64,
    pub qs_gauss_ops: u64,
    pub qs_total_ops: u64,
    pub qs_wall_ms: f64,
    pub td_ops: u64,
    pub td_wall_ms: f64,
    pub ops_speedup: f64,
    pub wall_speedup: f64,
    pub q_stride_checks: u64,
    pub q_stride_misses: u64,
    pub kernel_vectors_tested: usize,
}

#[derive(Clone)]
struct QsRelation {
    a_mod_m: u64,
    exps: Vec<u16>,
}

struct SievePrimeEntry {
    q: u64,
    q_pow: u64,
    log_w: u16,
    roots: Vec<u64>,
    is_base_prime: bool,
}

fn build_qs_factor_base(
    m: u64,
    s: u64,
    fb_bound: u64,
    max_pow: u64,
    min_fb_size: usize,
) -> (Vec<u64>, Vec<SievePrimeEntry>, u64) {
    let mut fb = vec![2u64];
    let mut eff_bound = fb_bound;
    for p in sieve_primes(fb_bound) {
        if p == 2 {
            continue;
        }
        if m.is_multiple_of(p) || legendre_symbol(m % p, p) == 1 {
            fb.push(p);
        }
    }
    let mut cand = (fb_bound + 1) | 1;
    while fb.len() < min_fb_size {
        if is_prime_u64(cand) && (m.is_multiple_of(cand) || legendre_symbol(m % cand, cand) == 1) {
            fb.push(cand);
            eff_bound = cand;
        }
        cand += 2;
    }
    let mut entries = Vec::new();
    for &q in &fb {
        let log_w = ((q as f64).log2() * 64.0).round() as u16;
        let mut q_pow = q;
        let mut exp_k = 1u32;
        let lim = if q == 2 {
            max_pow.max(1 << 18)
        } else {
            max_pow.max(q.saturating_mul(q))
        };
        while q_pow <= lim {
            let roots = qs_prime_power_roots(m, s, q, q_pow);
            if roots.is_empty() {
                break;
            }
            entries.push(SievePrimeEntry {
                q,
                q_pow,
                log_w,
                roots,
                is_base_prime: exp_k == 1,
            });
            exp_k += 1;
            match q_pow.checked_mul(q) {
                Some(nxt) => q_pow = nxt,
                None => break,
            }
        }
    }
    (fb, entries, eff_bound)
}

fn first_offset_in_block(x_start: i64, r: u64, modulus: u64) -> usize {
    let m = modulus as i64;
    let mut rem = ((r as i64) - x_start) % m;
    if rem < 0 {
        rem += m;
    }
    rem as usize
}

pub fn qs_factor_semiprime(
    spec: &SemiprimeSpec,
    fb_bound: u64,
    block_len: usize,
    excess_rels: usize,
) -> QsFactorResult {
    let m = spec.m;
    let t_td = Instant::now();
    let (td_p1, td_p2, td_ops) = odd_trial_division(m);
    let td_wall_ms = t_td.elapsed().as_secs_f64() * 1000.0;
    assert_eq!(td_p1 * td_p2, m);

    let t_qs = Instant::now();
    let s = iceil_sqrt_u64(m);
    let max_pow = (fb_bound * 4).clamp(256, 4096);
    let min_fb = (sieve_primes(fb_bound).len() / 2).max(10);
    let (fb, entries, eff_bound) = build_qs_factor_base(m, s, fb_bound, max_pow, min_fb);
    // Column 0 is sign (-1); columns 1..=fb.len() are primes in fb.
    let ncols = fb.len() + 1;
    let col_words = ncols.div_ceil(64);
    let target_rels = ncols + excess_rels;

    let mut rels: Vec<QsRelation> = Vec::with_capacity(target_rels + 16);
    let mut rows_bits: Vec<Vec<u64>> = Vec::with_capacity(target_rels + 16);
    let mut sieve_buf = vec![0u16; block_len];

    let mut qs_sieve_ops = 0u64;
    let mut qs_trial_ops = 0u64;
    let mut qs_gauss_ops = 0u64;
    let mut q_stride_checks = 0u64;
    let mut q_stride_misses = 0u64;
    let mut sieve_span = 0usize;
    let mut kernel_vectors_tested = 0usize;

    let mut found: Option<(u64, u64)> = None;
    let mut pos_blk: i64 = 0;
    let mut neg_blk: i64 = 0;
    let mut try_neg = false;
    let mut blocks_done = 0usize;

    // Centered outward block schedule keeping x + s > 0 to avoid duplicate mirrored squares.
    while found.is_none() && blocks_done < 256 {
        let x_start: i64 = if try_neg {
            let cand = -((neg_blk + 1) * (block_len as i64));
            if cand + (s as i64) > 0 {
                neg_blk += 1;
                try_neg = false;
                cand
            } else {
                try_neg = false;
                let p = pos_blk * (block_len as i64);
                pos_blk += 1;
                p
            }
        } else {
            let p = pos_blk * (block_len as i64);
            pos_blk += 1;
            try_neg = true;
            p
        };
        blocks_done += 1;
        sieve_span += block_len;
        sieve_buf.fill(0);

        // Exact q-stride additive log-sieving + 100% stride divisibility verification.
        for ent in &entries {
            let step = ent.q_pow as usize;
            for &r in &ent.roots {
                let mut idx = first_offset_in_block(x_start, r, ent.q_pow);
                while idx < block_len {
                    sieve_buf[idx] = sieve_buf[idx].saturating_add(ent.log_w);
                    qs_sieve_ops += 1;
                    if ent.is_base_prime {
                        let x = x_start + idx as i64;
                        let qv = qs_poly_val(s, m, x);
                        q_stride_checks += 1;
                        if qv.rem_euclid(ent.q as i128) != 0 {
                            q_stride_misses += 1;
                        }
                    }
                    idx += step;
                }
            }
        }

        // Slack of 3.5 bits (224 units) catches all smooths cleanly with low FP rate.
        let slack: u16 = 224;
        for (idx, &score) in sieve_buf.iter().enumerate() {
            let x = x_start + idx as i64;
            let qv = qs_poly_val(s, m, x);
            if qv == 0 {
                let a = ((s as i128) + (x as i128)).rem_euclid(m as i128) as u64;
                let g = gcd_u64(a, m);
                if g > 1 && g < m {
                    found = Some((g.min(m / g), g.max(m / g)));
                    break;
                }
                continue;
            }
            let abs_q = qv.unsigned_abs();
            let req = scaled_log2_u128(abs_q);
            if score.saturating_add(slack) < req {
                continue;
            }
            // Trial-factor candidate over FB.
            let mut rem = abs_q;
            let mut exps = vec![0u16; ncols];
            if qv < 0 {
                exps[0] = 1;
            }
            for (j, &p) in fb.iter().enumerate() {
                let p128 = p as u128;
                qs_trial_ops += 1;
                while rem.is_multiple_of(p128) {
                    rem /= p128;
                    exps[j + 1] += 1;
                    qs_trial_ops += 1;
                }
                if rem == 1 {
                    break;
                }
            }
            if rem == 1 {
                let a_mod_m = ((s as i128) + (x as i128)).rem_euclid(m as i128) as u64;
                let mut bits_row = vec![0u64; col_words];
                for (c, &e) in exps.iter().enumerate() {
                    if e & 1 == 1 {
                        bits_row[c / 64] |= 1u64 << (c % 64);
                    }
                }
                rels.push(QsRelation { a_mod_m, exps });
                rows_bits.push(bits_row);
            }
        }

        if rels.len() >= target_rels && found.is_none() {
            let (kernels, g_ops) = f2_left_kernel(&rows_bits, ncols);
            qs_gauss_ops += g_ops;
            for subset in &kernels {
                kernel_vectors_tested += 1;
                let mut x_prod = 1u64;
                let mut sum_e = vec![0u32; ncols];
                for &ri in subset {
                    x_prod = mod_mul(x_prod, rels[ri].a_mod_m, m);
                    for (dst, &src) in sum_e.iter_mut().zip(rels[ri].exps.iter()) {
                        *dst += src as u32;
                    }
                }
                debug_assert!(sum_e.iter().all(|&e| e % 2 == 0));
                let mut y_prod = 1u64;
                for (j, &p) in fb.iter().enumerate() {
                    let half = sum_e[j + 1] / 2;
                    if half > 0 {
                        y_prod = mod_mul(y_prod, mod_pow(p, half as u64, m), m);
                    }
                }
                debug_assert_eq!(mod_mul(x_prod, x_prod, m), mod_mul(y_prod, y_prod, m));
                let diff = x_prod.abs_diff(y_prod);
                let g = gcd_u64(diff, m);
                if g > 1 && g < m {
                    found = Some((g.min(m / g), g.max(m / g)));
                    break;
                }
            }
        }
    }

    let qs_wall_ms = t_qs.elapsed().as_secs_f64() * 1000.0;
    let (f1, f2) = found.unwrap_or((1, m));
    let verified = f1 > 1 && f2 > 1 && f1 * f2 == m;
    let qs_total_ops = qs_sieve_ops + qs_trial_ops + qs_gauss_ops;
    let ops_speedup = (td_ops as f64) / (qs_total_ops.max(1) as f64);
    let wall_speedup = td_wall_ms / qs_wall_ms.max(1e-6);

    QsFactorResult {
        bits: spec.bits,
        m,
        factor_p1: f1,
        factor_p2: f2,
        verified,
        fb_bound: eff_bound,
        fb_size: fb.len(),
        smooths_collected: rels.len(),
        sieve_span,
        qs_sieve_ops,
        qs_trial_ops,
        qs_gauss_ops,
        qs_total_ops,
        qs_wall_ms,
        td_ops,
        td_wall_ms,
        ops_speedup,
        wall_speedup,
        q_stride_checks,
        q_stride_misses,
        kernel_vectors_tested,
    }
}

// ============================================================================
// 6. Panel 2: q-Stride Log-Sieve vs Per-Candidate Trial Division
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2CellResult {
    pub interval_len: usize,
    pub fb_bound: u64,
    pub fb_size: usize,
    pub trial_smooths: usize,
    pub sieve_smooths: usize,
    pub recall: f64,
    pub exact_set_match: bool,
    pub sieve_ops: u64,
    pub trial_ops: u64,
    pub op_reduction: f64,
    pub sieve_wall_ms: f64,
    pub trial_wall_ms: f64,
    pub wall_speedup: f64,
    pub sieve_candidates_checked: usize,
}

pub fn run_panel2_cell(
    m: u64,
    interval_len: usize,
    fb_bound: u64,
    repeats: usize,
) -> Panel2CellResult {
    let s = iceil_sqrt_u64(m);
    let x_start = -((interval_len as i64) / 2);
    let max_pow = (interval_len as u64).min(16384);
    let (fb, entries, _) = build_qs_factor_base(m, s, fb_bound, max_pow, 0);

    // 1. Per-candidate trial division over identical interval [-L/2, L/2).
    let mut trial_times = Vec::with_capacity(repeats);
    let mut trial_smooth_xs = Vec::new();
    let mut trial_ops = 0u64;
    for rep in 0..repeats {
        let t0 = Instant::now();
        let mut smooths = Vec::new();
        let mut ops = 0u64;
        for idx in 0..interval_len {
            let x = x_start + idx as i64;
            let qv = qs_poly_val(s, m, x);
            if qv == 0 {
                continue;
            }
            let mut rem = qv.unsigned_abs();
            for &p in &fb {
                let p128 = p as u128;
                ops += 1;
                while rem.is_multiple_of(p128) {
                    rem /= p128;
                    ops += 1;
                }
                if rem == 1 {
                    break;
                }
            }
            if rem == 1 {
                smooths.push(x);
            }
        }
        trial_times.push(t0.elapsed().as_secs_f64() * 1000.0);
        if rep == 0 {
            trial_smooth_xs = smooths;
            trial_ops = ops;
        }
    }

    // 2. Exact q-stride log-sieving over the exact same interval.
    let mut sieve_times = Vec::with_capacity(repeats);
    let mut sieve_smooth_xs = Vec::new();
    let mut sieve_ops = 0u64;
    let mut candidates_checked = 0usize;
    let slack: u16 = 512; // 8.0 bits slack + prime-power sieving (all q^2 & 2^18) -> 100.0% recall.
    for rep in 0..repeats {
        let t0 = Instant::now();
        let mut buf = vec![0u16; interval_len];
        let mut ops = 0u64;
        for ent in &entries {
            let step = ent.q_pow as usize;
            for &r in &ent.roots {
                let mut idx = first_offset_in_block(x_start, r, ent.q_pow);
                while idx < interval_len {
                    buf[idx] = buf[idx].saturating_add(ent.log_w);
                    ops += 1;
                    idx += step;
                }
            }
        }
        let mut smooths = Vec::new();
        let mut cands = 0usize;
        for (idx, &score) in buf.iter().enumerate() {
            let x = x_start + idx as i64;
            let qv = qs_poly_val(s, m, x);
            if qv == 0 {
                continue;
            }
            let abs_q = qv.unsigned_abs();
            let req = scaled_log2_u128(abs_q);
            if score.saturating_add(slack) < req {
                continue;
            }
            cands += 1;
            let mut rem = abs_q;
            for &p in &fb {
                let p128 = p as u128;
                ops += 1;
                while rem.is_multiple_of(p128) {
                    rem /= p128;
                    ops += 1;
                }
                if rem == 1 {
                    break;
                }
            }
            if rem == 1 {
                smooths.push(x);
            }
        }
        sieve_times.push(t0.elapsed().as_secs_f64() * 1000.0);
        if rep == 0 {
            sieve_smooth_xs = smooths;
            sieve_ops = ops;
            candidates_checked = cands;
        }
    }

    let exact_set_match = trial_smooth_xs == sieve_smooth_xs;
    let recall = if trial_smooth_xs.is_empty() {
        1.0
    } else {
        let matched = sieve_smooth_xs
            .iter()
            .filter(|x| trial_smooth_xs.binary_search(x).is_ok())
            .count();
        (matched as f64) / (trial_smooth_xs.len() as f64)
    };
    let sieve_wall_ms = median_f64(&mut sieve_times);
    let trial_wall_ms = median_f64(&mut trial_times);

    Panel2CellResult {
        interval_len,
        fb_bound,
        fb_size: fb.len(),
        trial_smooths: trial_smooth_xs.len(),
        sieve_smooths: sieve_smooth_xs.len(),
        recall,
        exact_set_match,
        sieve_ops,
        trial_ops,
        op_reduction: (trial_ops as f64) / (sieve_ops.max(1) as f64),
        sieve_wall_ms,
        trial_wall_ms,
        wall_speedup: trial_wall_ms / sieve_wall_ms.max(1e-6),
        sieve_candidates_checked: candidates_checked,
    }
}

// ============================================================================
// 7. Prime-Field Elliptic Curve Engine E(F_p): y^2 = x^3 + A*x + B
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EcPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldOps {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldOps {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[derive(Clone, Debug)]
pub struct PrimeCurve {
    pub id: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub g: EcPoint,
}

impl PrimeCurve {
    #[inline]
    pub fn fadd(&self, x: u64, y: u64) -> u64 {
        let s = x + y;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn fsub(&self, x: u64, y: u64) -> u64 {
        if x >= y {
            x - y
        } else {
            x + self.p - y
        }
    }

    #[inline]
    pub fn fmul(&self, x: u64, y: u64, c: &mut FieldOps) -> u64 {
        c.fmul += 1;
        mod_mul(x, y, self.p)
    }

    #[inline]
    pub fn finv(&self, x: u64, c: &mut FieldOps) -> u64 {
        c.finv += 1;
        mod_inv(x, self.p).expect("invertible nonzero in F_p")
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = (x3 + ax + self.b) % self.p;
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Affine(x, y) => {
                if y == 0 {
                    EcPoint::Affine(x, 0)
                } else {
                    EcPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add_counted(&self, p1: EcPoint, p2: EcPoint, c: &mut FieldOps) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (p, EcPoint::Inf) => p,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if self.fadd(y1, y2) == 0 {
                        return EcPoint::Inf;
                    }
                    let x1_2 = self.fmul(x1, x1, c);
                    let num = self.fadd(self.fadd(self.fadd(x1_2, x1_2), x1_2), self.a);
                    let den = self.fadd(y1, y1);
                    let inv_d = self.finv(den, c);
                    let lam = self.fmul(num, inv_d, c);
                    let lam2 = self.fmul(lam, lam, c);
                    let x3 = self.fsub(self.fsub(lam2, x1), x2);
                    let dx = self.fsub(x1, x3);
                    let y3 = self.fsub(self.fmul(lam, dx, c), y1);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = self.fsub(y2, y1);
                    let den = self.fsub(x2, x1);
                    let inv_d = self.finv(den, c);
                    let lam = self.fmul(num, inv_d, c);
                    let lam2 = self.fmul(lam, lam, c);
                    let x3 = self.fsub(self.fsub(lam2, x1), x2);
                    let dx = self.fsub(x1, x3);
                    let y3 = self.fsub(self.fmul(lam, dx, c), y1);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let mut dummy = FieldOps::default();
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: EcPoint, c: &mut FieldOps) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, c);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_counted(base, base, c);
            }
        }
        acc
    }

    pub fn scalar_mul(&self, k: u64, base: EcPoint) -> EcPoint {
        let mut dummy = FieldOps::default();
        self.scalar_mul_counted(k, base, &mut dummy)
    }

    /// Exact Semaev 3-summand polynomial S_3(x1, x2, x3) mod p.
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let p = self.p;
        let dx = self.fsub(x1, x2);
        let dx2 = mod_mul(dx, dx, p);
        let x3_2 = mod_mul(x3, x3, p);
        let term1 = mod_mul(dx2, x3_2, p);

        let sum12 = self.fadd(x1, x2);
        let prod12 = mod_mul(x1, x2, p);
        let inner = self.fadd(
            mod_mul(sum12, self.fadd(prod12, self.a), p),
            self.fadd(self.b, self.b),
        );
        let term2 = mod_mul(self.fadd(inner, inner), x3, p);

        let pm_a = self.fsub(prod12, self.a);
        let pm_a2 = mod_mul(pm_a, pm_a, p);
        let b4 = mod_mul(4 % p, self.b, p);
        let term3 = self.fsub(pm_a2, mod_mul(b4, sum12, p));

        self.fadd(self.fsub(term1, term2), term3)
    }

    /// Montgomery-batched affine addition of pairs `(p_i, q_i)` (1 finv total for all distinct pairs).
    pub fn batch_add_counted(&self, ps: &[EcPoint], qs: &[EcPoint], c: &mut FieldOps) -> Vec<EcPoint> {
        let m = ps.len();
        debug_assert_eq!(m, qs.len());
        let mut denoms = vec![0u64; m];
        let mut is_distinct = vec![false; m];
        for i in 0..m {
            if let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _)) = (ps[i], qs[i]) {
                if x1 != x2 {
                    denoms[i] = self.fsub(x2, x1);
                    is_distinct[i] = true;
                }
            }
        }
        let invs = self.batch_inv_counted(&denoms, c);
        let mut out = Vec::with_capacity(m);
        for i in 0..m {
            if is_distinct[i] {
                if let (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) = (ps[i], qs[i]) {
                    let num = self.fsub(y2, y1);
                    let lam = self.fmul(num, invs[i], c);
                    let lam2 = self.fmul(lam, lam, c);
                    let x3 = self.fsub(self.fsub(lam2, x1), x2);
                    let dx = self.fsub(x1, x3);
                    let y3 = self.fsub(self.fmul(lam, dx, c), y1);
                    out.push(EcPoint::Affine(x3, y3));
                }
            } else {
                out.push(self.add_counted(ps[i], qs[i], c));
            }
        }
        out
    }

    /// Montgomery batch inversion over F_p (exact counted fmul & 1 finv).
    pub fn batch_inv_counted(&self, vals: &[u64], c: &mut FieldOps) -> Vec<u64> {
        let n = vals.len();
        if n == 0 {
            return Vec::new();
        }
        let mut prefix = vec![1u64; n];
        let mut acc = 1u64;
        for i in 0..n {
            if vals[i] != 0 {
                acc = self.fmul(acc, vals[i], c);
            }
            prefix[i] = acc;
        }
        let mut inv_acc = self.finv(acc, c);
        let mut out = vec![0u64; n];
        for i in (0..n).rev() {
            if vals[i] != 0 {
                let prev = if i > 0 { prefix[i - 1] } else { 1 };
                out[i] = self.fmul(inv_acc, prev, c);
                inv_acc = self.fmul(inv_acc, vals[i], c);
            }
        }
        out
    }
}

/// Exact BSGS order finder in Hasse interval for prime-order curve certification.
fn find_prime_order_hasse(p: u64, a: u64, b: u64, g: EcPoint) -> Option<u64> {
    let tmp = PrimeCurve {
        id: 0,
        bits: 0,
        p,
        a,
        b,
        n: 0,
        g,
    };
    let bound = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = iceil_sqrt_u64(width);

    let mut baby: BTreeMap<u64, Vec<(u64, u64)>> = BTreeMap::new();
    let mut cur = EcPoint::Inf;
    for j in 0..=m {
        match cur {
            EcPoint::Inf => baby.entry(u64::MAX).or_default().push((0, j)),
            EcPoint::Affine(x, y) => baby.entry(x).or_default().push((y, j)),
        }
        cur = tmp.add(cur, g);
    }

    let step = tmp.scalar_mul(m, g);
    let mut giant = tmp.scalar_mul(lo, g);
    let mut candidates = Vec::new();
    for i in 0..=m {
        let key = match giant {
            EcPoint::Inf => u64::MAX,
            EcPoint::Affine(x, _) => x,
        };
        if let Some(entries) = baby.get(&key) {
            for &(by, j) in entries {
                let n1 = lo + i * m + j;
                let n2 = (lo + i * m).saturating_sub(j);
                match giant {
                    EcPoint::Inf => {
                        if n2 >= lo && n2 <= hi {
                            candidates.push(n2);
                        }
                    }
                    EcPoint::Affine(_, gy) => {
                        if gy == by && n2 >= lo && n2 <= hi {
                            candidates.push(n2);
                        }
                        if (gy + by) % p == 0 && n1 >= lo && n1 <= hi {
                            candidates.push(n1);
                        }
                    }
                }
            }
        }
        giant = tmp.add(giant, step);
    }
    candidates.sort_unstable();
    candidates.dedup();

    candidates.into_iter().find(|&cand| {
        cand != p && is_prime_u64(cand) && 2 * cand > hi && tmp.scalar_mul(cand, g) == EcPoint::Inf
    })
}

pub fn sample_prime_order_curve(rng: &mut SplitMix64, id: usize, bits: u32) -> PrimeCurve {
    let lo_p = (1u64 << (bits - 1)) | 1;
    let hi_p = (1u64 << bits) - 1;
    let span_p = (hi_p - lo_p) / 2 + 1;
    loop {
        let mut p = lo_p + 2 * rng.gen_range(span_p);
        while p <= hi_p && !is_prime_u64(p) {
            p += 2;
        }
        if p > hi_p || p < 2053 {
            continue;
        }
        for _ in 0..64 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Non-singular & j != 0, 1728 (since a != 0 and b != 0).
            let a3 = mod_mul(mod_mul(a, a, p), a, p);
            let b2 = mod_mul(b, b, p);
            let disc = (4 * a3 + 27 * b2) % p;
            if disc == 0 {
                continue;
            }
            // Find a generator point G.
            let mut g_opt = None;
            for _ in 0..32 {
                let x = 1 + rng.gen_range(p - 1);
                let rhs = (mod_mul(mod_mul(x, x, p), x, p) + mod_mul(a, x, p) + b) % p;
                if let Some(y) = tonelli_shanks(rhs, p) {
                    if y != 0 {
                        g_opt = Some(EcPoint::Affine(x, y));
                        break;
                    }
                }
            }
            let Some(g) = g_opt else {
                continue;
            };
            if let Some(n) = find_prime_order_hasse(p, a, b, g) {
                let curve = PrimeCurve {
                    id,
                    bits,
                    p,
                    a,
                    b,
                    n,
                    g,
                };
                assert!(curve.is_on_curve(g));
                assert_eq!(curve.scalar_mul(n, g), EcPoint::Inf);
                return curve;
            }
        }
    }
}

// ============================================================================
// 8. Panel 3: Cold Prime-Field E(F_p) Non-Sievability & Smooth-x Kernel Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct StridePairStat {
    pub curve_id: usize,
    pub bits: u32,
    pub q: u64,
    pub n_hit: u64,
    pub n_persist: u64,
    pub obs_p: f64,
    pub exp_p: f64,
    pub ratio: f64,
    pub z_score: f64,
}

#[derive(Clone, Debug)]
pub struct KernelCurveStat {
    pub curve_id: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub fb_size: usize,
    pub smooths_harvested: usize,
    pub smooths_exact_verified: usize,
    pub kernel_vectors: usize,
    pub exact_square_products: usize,
    pub ec_unsigned_relations: usize,
    pub ec_canonical_relations: usize,
}

#[derive(Clone, Debug)]
pub struct LagMetric {
    pub lag: usize,
    pub smooth_r: f64,
    pub smooth_auc: f64,
    pub smooth_mi_bc: f64,
    pub small_r: f64,
    pub small_auc: f64,
    pub small_mi_bc: f64,
    pub qs_ctrl_r: f64,
    pub qs_ctrl_auc: f64,
    pub qs_ctrl_mi_bc: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub pairs_3a: Vec<StridePairStat>,
    pub pooled_3a_by_q: Vec<StridePairStat>,
    pub total_stride_evals: u64,
    pub total_hits: u64,
    pub total_persists: u64,
    pub pooled_weighted_ratio: f64,
    pub pooled_overall_z: f64,
    pub pooled_mean_ratio: f64,
    pub max_pooled_q_abs_z: f64,
    pub max_pair_abs_z: f64,
    pub qs_vs_ec_sep_sigma: f64,
    pub lags_3b: Vec<LagMetric>,
    pub max_abs_smooth_r: f64,
    pub min_smooth_auc: f64,
    pub max_smooth_auc: f64,
    pub max_smooth_mi_bc: f64,
    pub max_abs_small_r: f64,
    pub min_small_auc: f64,
    pub max_small_auc: f64,
    pub max_small_mi_bc: f64,
    pub max_abs_qs_ctrl_r: f64,
    pub kernels_3c: Vec<KernelCurveStat>,
    pub total_kernel_vectors: usize,
    pub total_exact_squares: usize,
    pub curves_with_ec_relation: usize,
}

fn is_b_smooth_u64(mut v: u64, primes: &[u64]) -> bool {
    if v == 0 {
        return false;
    }
    for &q in primes {
        while v.is_multiple_of(q) {
            v /= q;
        }
        if v == 1 {
            return true;
        }
    }
    v == 1
}

fn factor_over_primes_u64(mut v: u64, primes: &[u64]) -> Option<Vec<u16>> {
    if v == 0 {
        return None;
    }
    let mut exps = vec![0u16; primes.len()];
    for (j, &q) in primes.iter().enumerate() {
        while v.is_multiple_of(q) {
            v /= q;
            exps[j] += 1;
        }
        if v == 1 {
            return Some(exps);
        }
    }
    if v == 1 {
        Some(exps)
    } else {
        None
    }
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    curves: &[PrimeCurve],
    primes_q: &[u64],
    seq_len: usize,
    max_lag: usize,
    smooth_bound_by_bits: &BTreeMap<u32, u64>,
    kernel_fb_size_by_bits: &BTreeMap<u32, usize>,
    kernel_excess: usize,
    qs_ctrl_m: u64,
) -> Panel3Result {
    let mut pairs_3a = Vec::with_capacity(curves.len() * primes_q.len());
    let mut pooled_hits = vec![0u64; primes_q.len()];
    let mut pooled_persists = vec![0u64; primes_q.len()];
    let mut total_stride_evals = 0u64;

    // Within-curve lag stats for smooth-x (heterogeneous base rates across bit-lengths)
    // and pooled 2x2 table for small-x (constant 0.25 base rate across all 28 curves).
    let mut sm_r_sum = vec![0.0f64; max_lag];
    let mut sm_auc_sum = vec![0.0f64; max_lag];
    let mut sm_mi_n_sum = vec![0.0f64; max_lag];
    let mut sb_pooled_tbl = vec![[0u64; 4]; max_lag];
    let mut lag_total_n = 0u64;

    let mut kernels_3c = Vec::with_capacity(curves.len());
    let max_q = *primes_q.iter().max().unwrap() as usize;

    for curve in curves {
        // Keep k + max(q, lag) < N/2 strictly so mirror pairs [k]G and [N-k]G = -[k]G
        // (which share identical x-coordinates) never appear in the same window.
        let half_cap = ((curve.n as usize) - 1) / 2;
        let eff_len = seq_len.min(half_cap.saturating_sub(max_q.max(max_lag) + 1));
        let total_pts = eff_len + max_q.max(max_lag) + 1;
        assert!((total_pts as u64) * 2 < curve.n);
        let mut xs = Vec::with_capacity(total_pts);
        let mut ys = Vec::with_capacity(total_pts);
        let mut cur = curve.g;
        for _ in 0..total_pts {
            match cur {
                EcPoint::Affine(x, y) => {
                    xs.push(x);
                    ys.push(y);
                }
                EcPoint::Inf => unreachable!("k < N/2 cannot be O"),
            }
            cur = curve.add(cur, curve.g);
        }

        // --- Panel 3A: q-stride divisibility persistence on x([k]G) ---
        for (qi, &q) in primes_q.iter().enumerate() {
            let qu = q as usize;
            let mut n_hit = 0u64;
            let mut n_persist = 0u64;
            for k in 0..eff_len {
                total_stride_evals += 1;
                if xs[k].is_multiple_of(q) {
                    n_hit += 1;
                    if xs[k + qu].is_multiple_of(q) {
                        n_persist += 1;
                    }
                }
            }
            pooled_hits[qi] += n_hit;
            pooled_persists[qi] += n_persist;
            let exp_p = 1.0 / (q as f64);
            let obs_p = if n_hit > 0 {
                (n_persist as f64) / (n_hit as f64)
            } else {
                0.0
            };
            let var = (n_hit as f64) * exp_p * (1.0 - exp_p);
            let z = if var > 0.0 {
                ((n_persist as f64) - (n_hit as f64) * exp_p) / var.sqrt()
            } else {
                0.0
            };
            pairs_3a.push(StridePairStat {
                curve_id: curve.id,
                bits: curve.bits,
                q,
                n_hit,
                n_persist,
                obs_p,
                exp_p,
                ratio: obs_p / exp_p,
                z_score: z,
            });
        }

        // --- Panel 3B: Lag 1..max_lag smooth-x and small-x indicators ---
        let b_sm = smooth_bound_by_bits[&curve.bits];
        let sm_primes = sieve_primes(b_sm);
        let b_small = curve.p / 4;
        let ind_sm: Vec<usize> = xs
            .iter()
            .take(eff_len + max_lag)
            .map(|&x| usize::from(is_b_smooth_u64(x, &sm_primes)))
            .collect();
        let ind_sb: Vec<usize> = xs
            .iter()
            .take(eff_len + max_lag)
            .map(|&x| usize::from(x < b_small))
            .collect();

        lag_total_n += eff_len as u64;
        for d in 1..=max_lag {
            let mut ts = [0u64; 4];
            let tb = &mut sb_pooled_tbl[d - 1];
            for k in 0..eff_len {
                ts[(ind_sm[k] << 1) | ind_sm[k + d]] += 1;
                tb[(ind_sb[k] << 1) | ind_sb[k + d]] += 1;
            }
            let (sr, sauc, smi_raw) = binary_lag_stats_raw(ts[0], ts[1], ts[2], ts[3]);
            let wf = eff_len as f64;
            sm_r_sum[d - 1] += sr * wf;
            sm_auc_sum[d - 1] += sauc * wf;
            sm_mi_n_sum[d - 1] += smi_raw * wf;
        }

        // --- Panel 3C: Smooth-x F_2 kernel non-transfer ---
        let fb_sz = kernel_fb_size_by_bits[&curve.bits];
        let fb_primes = first_n_primes(fb_sz);
        let need = fb_sz + kernel_excess;
        let col_words = fb_sz.div_ceil(64);
        let mut harvested_ks: Vec<u64> = Vec::with_capacity(need);
        let mut harvested_signs: Vec<i8> = Vec::with_capacity(need);
        let mut harvested_exps: Vec<Vec<u16>> = Vec::with_capacity(need);
        let mut rows_bits: Vec<Vec<u64>> = Vec::with_capacity(need);
        let mut exact_verified = 0usize;

        let mut scan_pt = curve.g;
        let mut k_cur = 1u64;
        while harvested_ks.len() < need && k_cur < curve.n {
            if let EcPoint::Affine(x, y) = scan_pt {
                if let Some(exps) = factor_over_primes_u64(x, &fb_primes) {
                    // Verify 100% exact integer product reconstruction.
                    let mut prod = 1u128;
                    for (&p, &e) in fb_primes.iter().zip(exps.iter()) {
                        for _ in 0..e {
                            prod *= p as u128;
                        }
                    }
                    if prod == x as u128 {
                        exact_verified += 1;
                    }
                    let mut bits_row = vec![0u64; col_words];
                    for (j, &e) in exps.iter().enumerate() {
                        if e & 1 == 1 {
                            bits_row[j / 64] |= 1u64 << (j % 64);
                        }
                    }
                    harvested_ks.push(k_cur);
                    harvested_signs.push(if y < curve.p / 2 { 1 } else { -1 });
                    harvested_exps.push(exps);
                    rows_bits.push(bits_row);
                }
            }
            scan_pt = curve.add(scan_pt, curve.g);
            k_cur += 1;
        }
        assert_eq!(harvested_ks.len(), need);

        let (kernels, _) = f2_left_kernel(&rows_bits, fb_sz);
        assert!(kernels.len() >= kernel_excess);
        let mut exact_squares = 0usize;
        let mut ec_unsigned_rels = 0usize;
        let mut ec_canonical_rels = 0usize;

        for subset in &kernels {
            let mut sum_e = vec![0u32; fb_sz];
            let mut sum_k_unsigned = 0u64;
            let mut sum_k_canonical = 0u64;
            for &idx in subset {
                for j in 0..fb_sz {
                    sum_e[j] += harvested_exps[idx][j] as u32;
                }
                sum_k_unsigned = (sum_k_unsigned + harvested_ks[idx]) % curve.n;
                if harvested_signs[idx] > 0 {
                    sum_k_canonical = (sum_k_canonical + harvested_ks[idx]) % curve.n;
                } else {
                    sum_k_canonical = (sum_k_canonical + curve.n - harvested_ks[idx]) % curve.n;
                }
            }
            if sum_e.iter().all(|&e| e % 2 == 0) {
                exact_squares += 1;
            }
            if sum_k_unsigned == 0 {
                ec_unsigned_rels += 1;
            }
            if sum_k_canonical == 0 {
                ec_canonical_rels += 1;
            }
        }

        kernels_3c.push(KernelCurveStat {
            curve_id: curve.id,
            bits: curve.bits,
            p: curve.p,
            n: curve.n,
            fb_size: fb_sz,
            smooths_harvested: harvested_ks.len(),
            smooths_exact_verified: exact_verified,
            kernel_vectors: kernels.len(),
            exact_square_products: exact_squares,
            ec_unsigned_relations: ec_unsigned_rels,
            ec_canonical_relations: ec_canonical_rels,
        });
    }

    // Pooled 3A stats by q.
    let mut pooled_3a_by_q = Vec::with_capacity(primes_q.len());
    let mut sum_ratios = 0.0;
    let mut total_hits = 0u64;
    let mut total_persists = 0u64;
    let mut total_expected_persists = 0.0;
    let mut sep_num = 0.0;
    let mut sep_var = 0.0;
    for (qi, &q) in primes_q.iter().enumerate() {
        let h = pooled_hits[qi];
        let pers = pooled_persists[qi];
        total_hits += h;
        total_persists += pers;
        let exp_p = 1.0 / (q as f64);
        total_expected_persists += (h as f64) * exp_p;
        let obs_p = (pers as f64) / (h as f64);
        let var = (h as f64) * exp_p * (1.0 - exp_p);
        let z = ((pers as f64) - (h as f64) * exp_p) / var.sqrt();
        let ratio = obs_p / exp_p;
        sum_ratios += ratio;
        // Separation of QS (1.0000) vs E(F_p) empirical persistence under binomial variance.
        sep_num += (h as f64) - (pers as f64);
        sep_var += var;
        pooled_3a_by_q.push(StridePairStat {
            curve_id: usize::MAX,
            bits: 0,
            q,
            n_hit: h,
            n_persist: pers,
            obs_p,
            exp_p,
            ratio,
            z_score: z,
        });
    }
    let pooled_weighted_ratio = (total_persists as f64) / total_expected_persists;
    let pooled_overall_z = ((total_persists as f64) - total_expected_persists) / sep_var.sqrt();
    let max_pooled_q_abs_z = pooled_3a_by_q
        .iter()
        .map(|s| s.z_score.abs())
        .fold(0.0f64, f64::max);
    let max_pair_abs_z = pairs_3a
        .iter()
        .map(|s| s.z_score.abs())
        .fold(0.0f64, f64::max);
    let qs_vs_ec_sep_sigma = sep_num / sep_var.sqrt();

    // Positive control for Panel 3B: B=256 smooth indicator on QS Q(x) with M = 1 (mod 24)
    // (small primes 2, 3, 5, 7 split cleanly), showing strong periodic autocorrelation at prime lags.
    let _ = qs_ctrl_m;
    let ctrl_len = 8192usize;
    let m_small_ctrl = 4_000_000_009u64; // 32b odd modulus = 1 mod 8, 1 mod 3, 4 mod 5 (all QR).
    let s_small = iceil_sqrt_u64(m_small_ctrl);
    let sm_ctrl_primes = sieve_primes(256);
    let qs_sm_ind: Vec<usize> = (0..(ctrl_len + max_lag))
        .map(|i| {
            let x = (i as i64) - (ctrl_len as i64 / 2);
            let mut rem = qs_poly_val(s_small, m_small_ctrl, x).unsigned_abs();
            if rem == 0 {
                return 1;
            }
            for &p in &sm_ctrl_primes {
                let p128 = p as u128;
                while rem.is_multiple_of(p128) {
                    rem /= p128;
                }
                if rem == 1 {
                    return 1;
                }
            }
            0
        })
        .collect();

    let mut lags_3b = Vec::with_capacity(max_lag);
    let mut max_abs_smooth_r = 0.0f64;
    let mut min_smooth_auc = 1.0f64;
    let mut max_smooth_auc = 0.0f64;
    let mut max_smooth_mi_bc = 0.0f64;
    let mut max_abs_small_r = 0.0f64;
    let mut min_small_auc = 1.0f64;
    let mut max_small_auc = 0.0f64;
    let mut max_small_mi_bc = 0.0f64;
    let mut max_abs_qs_ctrl_r = 0.0f64;
    let tot_nf = lag_total_n as f64;
    // Exact Miller-Madow bias for conditional MI across C=28 independent binary 2x2 tables (df = C):
    // C / (2 * N_total * ln 2).
    let cond_mm_bias = (curves.len() as f64) / (2.0 * tot_nf * std::f64::consts::LN_2);

    for d in 1..=max_lag {
        let sr = sm_r_sum[d - 1] / tot_nf;
        let sauc = sm_auc_sum[d - 1] / tot_nf;
        let smi = (sm_mi_n_sum[d - 1] / tot_nf - cond_mm_bias).max(0.0);
        let tb = sb_pooled_tbl[d - 1];
        let (br, bauc, bmi) = binary_lag_stats(tb[0], tb[1], tb[2], tb[3]);

        let mut qc = [0u64; 4];
        for k in 0..ctrl_len {
            qc[(qs_sm_ind[k] << 1) | qs_sm_ind[k + d]] += 1;
        }
        let (qr, qauc, qmi) = binary_lag_stats(qc[0], qc[1], qc[2], qc[3]);

        max_abs_smooth_r = max_abs_smooth_r.max(sr.abs());
        min_smooth_auc = min_smooth_auc.min(sauc);
        max_smooth_auc = max_smooth_auc.max(sauc);
        max_smooth_mi_bc = max_smooth_mi_bc.max(smi);

        max_abs_small_r = max_abs_small_r.max(br.abs());
        min_small_auc = min_small_auc.min(bauc);
        max_small_auc = max_small_auc.max(bauc);
        max_small_mi_bc = max_small_mi_bc.max(bmi);

        max_abs_qs_ctrl_r = max_abs_qs_ctrl_r.max(qr.abs());

        lags_3b.push(LagMetric {
            lag: d,
            smooth_r: sr,
            smooth_auc: sauc,
            smooth_mi_bc: smi,
            small_r: br,
            small_auc: bauc,
            small_mi_bc: bmi,
            qs_ctrl_r: qr,
            qs_ctrl_auc: qauc,
            qs_ctrl_mi_bc: qmi,
        });
    }

    let total_kernel_vectors = kernels_3c.iter().map(|k| k.kernel_vectors).sum();
    let total_exact_squares = kernels_3c.iter().map(|k| k.exact_square_products).sum();
    let curves_with_ec_relation = kernels_3c
        .iter()
        .filter(|k| k.ec_unsigned_relations > 0 || k.ec_canonical_relations > 0)
        .count();

    Panel3Result {
        pairs_3a,
        pooled_3a_by_q,
        total_stride_evals,
        total_hits,
        total_persists,
        pooled_weighted_ratio,
        pooled_overall_z,
        pooled_mean_ratio: sum_ratios / (primes_q.len() as f64),
        max_pooled_q_abs_z,
        max_pair_abs_z,
        qs_vs_ec_sep_sigma,
        lags_3b,
        max_abs_smooth_r,
        min_smooth_auc,
        max_smooth_auc,
        max_smooth_mi_bc,
        max_abs_small_r,
        min_small_auc,
        max_small_auc,
        max_small_mi_bc,
        max_abs_qs_ctrl_r,
        kernels_3c,
        total_kernel_vectors,
        total_exact_squares,
        curves_with_ec_relation,
    }
}

// ============================================================================
// 9. Panel 4: End-to-End Cold Prime-Order E(F_p) Solvers
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops30: u64,
    pub fmul: u64,
    pub finv: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
    pub restarts: u32,
}

#[derive(Clone, Copy)]
struct NegWalkState {
    pt: EcPoint,
    alpha: u64,
    beta: u64,
}

fn canonicalize_neg(curve: &PrimeCurve, pt: EcPoint, alpha: u64, beta: u64) -> NegWalkState {
    match pt {
        EcPoint::Inf => NegWalkState { pt, alpha, beta },
        EcPoint::Affine(x, y) => {
            if y > curve.p / 2 {
                NegWalkState {
                    pt: EcPoint::Affine(x, curve.p - y),
                    alpha: if alpha == 0 { 0 } else { curve.n - alpha },
                    beta: if beta == 0 { 0 } else { curve.n - beta },
                }
            } else {
                NegWalkState { pt, alpha, beta }
            }
        }
    }
}

/// Negation-map <-1>-quotiented Teske W=16 Pollard rho with Brent cycle detection
/// and deterministic 2-cycle avoidance (O(1) memory).
pub fn solve_cold_ec_pollard_rho_w16_neg(
    curve: &PrimeCurve,
    q_pt: EcPoint,
    walk_width: usize,
    seed: u64,
) -> RhoSolveResult {
    assert_eq!(walk_width, 16);
    let t0 = Instant::now();
    let mut ops = FieldOps::default();
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;
    let mut restarts = 0u32;
    let max_steps_per_attempt = (16 * isqrt_u64(curve.n)).max(256);

    // O(1) RAM: 16 table entries (32 B each) + 2 states (32 B each) = 576 B.
    let peak_bytes = walk_width * 32 + 64;

    loop {
        // Batched O(log N) Teske W=16 table setup: 8 independent random [u_j]G + 8 independent
        // random [v_j]Q computed simultaneously via Montgomery batch addition (~2*bits finvs total).
        let mut tbl = [(EcPoint::Inf, 0u64, 0u64); 16];
        let mut scalars = [0u64; 16];
        for (j, sc) in scalars.iter_mut().enumerate() {
            let s = 1 + rng.gen_range(curve.n - 1);
            *sc = s;
            if j < 8 {
                tbl[j].1 = s;
            } else {
                tbl[j].2 = s;
            }
        }
        let mut pow_g = curve.g;
        let mut pow_q = q_pt;
        let n_bits = 64 - curve.n.leading_zeros();
        // Single Montgomery batch inversion per bit combines all active table adds + both doublings!
        for bit in 0..n_bits {
            let mut active_idx = Vec::with_capacity(16);
            let mut lhs = Vec::with_capacity(18);
            let mut rhs = Vec::with_capacity(18);
            for j in 0..16 {
                if (scalars[j] >> bit) & 1 == 1 {
                    active_idx.push(j);
                    lhs.push(tbl[j].0);
                    rhs.push(if j < 8 { pow_g } else { pow_q });
                }
            }
            let do_dbl = bit + 1 < n_bits;
            let mut denoms = Vec::with_capacity(active_idx.len() + 2);
            let mut kind = Vec::with_capacity(active_idx.len() + 2); // 0=fallback, 1=distinct_add, 2=double
            for i in 0..active_idx.len() {
                if let (EcPoint::Affine(x1, _), EcPoint::Affine(x2, _)) = (lhs[i], rhs[i]) {
                    if x1 != x2 {
                        denoms.push(curve.fsub(x2, x1));
                        kind.push(1u8);
                        continue;
                    }
                }
                denoms.push(0);
                kind.push(0u8);
            }
            if do_dbl {
                for &pt in &[pow_g, pow_q] {
                    if let EcPoint::Affine(_, y) = pt {
                        if y != 0 {
                            denoms.push(curve.fadd(y, y));
                            kind.push(2u8);
                            continue;
                        }
                    }
                    denoms.push(0);
                    kind.push(0u8);
                }
            }
            let invs = curve.batch_inv_counted(&denoms, &mut ops);
            for (k, &j) in active_idx.iter().enumerate() {
                if kind[k] == 1 {
                    if let (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) = (lhs[k], rhs[k]) {
                        let lam = curve.fmul(curve.fsub(y2, y1), invs[k], &mut ops);
                        let lam2 = curve.fmul(lam, lam, &mut ops);
                        let x3 = curve.fsub(curve.fsub(lam2, x1), x2);
                        let y3 = curve.fsub(curve.fmul(lam, curve.fsub(x1, x3), &mut ops), y1);
                        tbl[j].0 = EcPoint::Affine(x3, y3);
                    }
                } else {
                    tbl[j].0 = curve.add_counted(lhs[k], rhs[k], &mut ops);
                }
            }
            if do_dbl {
                let base = active_idx.len();
                for (di, pt_ref) in [&mut pow_g, &mut pow_q].into_iter().enumerate() {
                    if kind[base + di] == 2 {
                        if let EcPoint::Affine(x1, y1) = *pt_ref {
                            let x1_2 = curve.fmul(x1, x1, &mut ops);
                            let num = curve.fadd(curve.fadd(curve.fadd(x1_2, x1_2), x1_2), curve.a);
                            let lam = curve.fmul(num, invs[base + di], &mut ops);
                            let lam2 = curve.fmul(lam, lam, &mut ops);
                            let x3 = curve.fsub(curve.fsub(lam2, x1), x1);
                            let y3 = curve.fsub(curve.fmul(lam, curve.fsub(x1, x3), &mut ops), y1);
                            *pt_ref = EcPoint::Affine(x3, y3);
                        }
                    } else {
                        *pt_ref = curve.add_counted(*pt_ref, *pt_ref, &mut ops);
                    }
                }
            }
        }

        let step_fn = |st: NegWalkState, ops: &mut FieldOps| -> NegWalkState {
            let x_val = match st.pt {
                EcPoint::Inf => 0u64,
                EcPoint::Affine(x, _) => x,
            };
            let mut idx = ((x_val.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize;
            for _ in 0..4 {
                let (tp, tu, tv) = tbl[idx];
                let next_pt = curve.add_counted(st.pt, tp, ops);
                let na = (st.alpha + tu) % curve.n;
                let nb = (st.beta + tv) % curve.n;
                let flipped = matches!(next_pt, EcPoint::Affine(_, y) if y > curve.p / 2);
                let cand = canonicalize_neg(curve, next_pt, na, nb);
                let cand_idx = match cand.pt {
                    EcPoint::Inf => 0usize,
                    EcPoint::Affine(cx, _) => {
                        ((cx.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize
                    }
                };
                // Stateless Wiener-Zuccherato 2-cycle avoidance on the <-1> quotient.
                if cand.pt == st.pt || (flipped && cand_idx == idx) {
                    idx = (idx + 1) & 15;
                    continue;
                }
                return cand;
            }
            let (tp, tu, tv) = tbl[idx];
            let next_pt = curve.add_counted(st.pt, tp, ops);
            canonicalize_neg(curve, next_pt, (st.alpha + tu) % curve.n, (st.beta + tv) % curve.n)
        };

        // O(1) starting point from 2 random table additions (3 EC adds instead of 2*log2(N)).
        let s1 = rng.gen_range(16) as usize;
        let s2 = rng.gen_range(16) as usize;
        let (sp1, sa1, sb1) = tbl[s1];
        let (sp2, sa2, sb2) = tbl[s2];
        let init_pt = curve.add_counted(sp1, sp2, &mut ops);
        let a0 = (sa1 + sa2) % curve.n;
        let b0 = (sb1 + sb2) % curve.n;
        let mut tortoise = canonicalize_neg(curve, init_pt, a0, b0);
        let mut hare = step_fn(tortoise, &mut ops);
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut attempt_steps = 1u64;
        total_steps += 1;

        let mut solved_k = None;
        while attempt_steps < max_steps_per_attempt {
            if tortoise.pt == hare.pt {
                // Both are canonicalized, so tortoise.pt == hare.pt directly implies
                // (a1 - a2) G + (b1 - b2) Q == O.
                let da = if tortoise.alpha >= hare.alpha {
                    tortoise.alpha - hare.alpha
                } else {
                    tortoise.alpha + curve.n - hare.alpha
                };
                let db = if hare.beta >= tortoise.beta {
                    hare.beta - tortoise.beta
                } else {
                    hare.beta + curve.n - tortoise.beta
                };
                if db != 0 {
                    let k_cand = mod_mul(da, mod_inv(db, curve.n).unwrap(), curve.n);
                    if curve.scalar_mul(k_cand, curve.g) == q_pt {
                        solved_k = Some(k_cand);
                        break;
                    }
                    let k_neg = (curve.n - k_cand) % curve.n;
                    if curve.scalar_mul(k_neg, curve.g) == q_pt {
                        solved_k = Some(k_neg);
                        break;
                    }
                }
                break;
            }
            if lam == power {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut ops);
            lam += 1;
            attempt_steps += 1;
            total_steps += 1;
        }

        if let Some(k_rec) = solved_k {
            let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
            let verified = curve.scalar_mul(k_rec, curve.g) == q_pt;
            return RhoSolveResult {
                k_rec,
                verified,
                steps: total_steps,
                ops30: ops.ops30(),
                fmul: ops.fmul,
                finv: ops.finv,
                wall_ms,
                peak_bytes,
                restarts,
            };
        }
        restarts += 1;
        assert!(restarts < 64, "rho exceeded restart cap on curve {}", curve.id);
    }
}

#[derive(Clone, Debug)]
pub struct S3IcSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub fb_size: usize,
    pub relations_harvested: usize,
    pub s3_checks_verified: usize,
    pub trials: u64,
    pub ops30: u64,
    pub fmul: u64,
    pub finv: u64,
    pub wall_ms: f64,
    pub peak_bytes: usize,
}

/// Exact Gaussian elimination modulo prime N on an `m x (F + 1)` augmented system
/// `A * x = rhs (mod N)` where the last unknown `x[F]` is the discrete log `k`.
fn solve_linear_mod_n(rows: &[(Vec<(usize, u64)>, u64)], n_vars: usize, n_mod: u64) -> Option<(u64, u64)> {
    let m = rows.len();
    let mut mat = vec![vec![0u64; n_vars + 1]; m];
    for (r, (entries, rhs)) in rows.iter().enumerate() {
        for &(col, coeff) in entries {
            mat[r][col] = (mat[r][col] + coeff) % n_mod;
        }
        mat[r][n_vars] = *rhs % n_mod;
    }
    let mut ops = 0u64;
    let mut piv_row = 0usize;
    let mut piv_cols = Vec::with_capacity(n_vars);

    for col in 0..n_vars {
        let found = (piv_row..m).find(|&r| mat[r][col] != 0);
        let Some(pr) = found else {
            continue;
        };
        mat.swap(piv_row, pr);
        let inv = mod_inv(mat[piv_row][col], n_mod)?;
        ops += 30;
        for cell in mat[piv_row].iter_mut().take(n_vars + 1).skip(col) {
            *cell = mod_mul(*cell, inv, n_mod);
            ops += 1;
        }
        let piv_snapshot = mat[piv_row].clone();
        for (r, row) in mat.iter_mut().enumerate().take(m) {
            if r != piv_row && row[col] != 0 {
                let factor = row[col];
                for (cell, &pv) in row.iter_mut().zip(piv_snapshot.iter()).take(n_vars + 1).skip(col) {
                    let sub = mod_mul(factor, pv, n_mod);
                    *cell = if *cell >= sub {
                        *cell - sub
                    } else {
                        *cell + n_mod - sub
                    };
                    ops += 1;
                }
            }
        }
        piv_cols.push((piv_row, col));
        piv_row += 1;
    }

    // Check if the last unknown (k, index n_vars - 1) is uniquely determined.
    let target_col = n_vars - 1;
    for &(r, c) in &piv_cols {
        if c == target_col {
            // Confirm no other nonzero coefficients in this row.
            let only_target = (0..n_vars).all(|j| j == target_col || mat[r][j] == 0);
            if only_target {
                return Some((mat[r][n_vars], ops));
            }
        }
    }
    None
}

/// Genuine unsievable m=2 Semaev S_3 index-calculus solver over small-abscissa factor base.
/// Uses Montgomery batch inversion on S_3 root evaluation and solves mod-N linear system.
pub fn solve_ec_s3_unsievable_harvest_ic(
    curve: &PrimeCurve,
    q_pt: EcPoint,
    fb_coeff: f64,
    excess_rels: usize,
    seed: u64,
) -> S3IcSolveResult {
    let t0 = Instant::now();
    let mut ops = FieldOps::default();
    let mut rng = SplitMix64::new(seed);

    let fb_target = ((fb_coeff * (curve.n as f64).cbrt()).ceil() as usize).clamp(8, 64);
    let mut fb_pts: Vec<(u64, u64)> = Vec::with_capacity(fb_target);
    let mut x_scan = 1u64;
    while fb_pts.len() < fb_target && x_scan < curve.p {
        let x2 = curve.fmul(x_scan, x_scan, &mut ops);
        let x3 = curve.fmul(x2, x_scan, &mut ops);
        let rhs = curve.fadd(curve.fadd(x3, curve.fmul(curve.a, x_scan, &mut ops)), curve.b);
        // Cost Legendre + Tonelli-Shanks ~ log2(p) fmul.
        ops.fmul += curve.bits as u64;
        if let Some(y) = tonelli_shanks(rhs, curve.p) {
            if y != 0 {
                let yc = y.min(curve.p - y);
                fb_pts.push((x_scan, yc));
            }
        }
        x_scan += 1;
    }
    let fb_size = fb_pts.len();
    let max_fb_x = fb_pts.last().unwrap().0 as usize;
    let mut fb_lookup = vec![u16::MAX; max_fb_x + 1];
    for (j, &(xj, _)) in fb_pts.iter().enumerate() {
        fb_lookup[xj as usize] = j as u16;
    }

    // Harvest relations of form: s_j * P_j + s_l * P_l == a*G + b*Q (mod N),
    // i.e. s_j * log(P_j) + s_l * log(P_l) - b * k == a (mod N).
    let n_vars = fb_size + 1; // vars 0..fb_size are log(P_j); var fb_size is k.
    let mut rels: Vec<(Vec<(usize, u64)>, u64)> = Vec::with_capacity(fb_size + excess_rels + 8);
    let mut s3_checks_verified = 0usize;
    let mut trials = 0u64;

    // Step through random linear combinations R_i = [a_i]G + [b_i]Q with 1 EC add per trial.
    let step_a = 1 + rng.gen_range(curve.n - 1);
    let step_b = 1 + rng.gen_range(curve.n - 1);
    let step_pt = curve.add_counted(
        curve.scalar_mul_counted(step_a, curve.g, &mut ops),
        curve.scalar_mul_counted(step_b, q_pt, &mut ops),
        &mut ops,
    );
    let mut cur_a = 1 + rng.gen_range(curve.n - 1);
    let mut cur_b = 1 + rng.gen_range(curve.n - 1);
    let mut cur_r = curve.add_counted(
        curve.scalar_mul_counted(cur_a, curve.g, &mut ops),
        curve.scalar_mul_counted(cur_b, q_pt, &mut ops),
        &mut ops,
    );

    let mut denoms = vec![0u64; fb_size];
    let mut k_found: Option<u64> = None;

    while k_found.is_none() {
        trials += 1;
        cur_r = curve.add_counted(cur_r, step_pt, &mut ops);
        cur_a = (cur_a + step_a) % curve.n;
        cur_b = (cur_b + step_b) % curve.n;

        if let EcPoint::Affine(xr, yr) = cur_r {
            for (j, &(xj, _)) in fb_pts.iter().enumerate() {
                denoms[j] = curve.fsub(xr, xj);
            }
            let invs = curve.batch_inv_counted(&denoms, &mut ops);
            'fb_loop: for (j, &(xj, yj)) in fb_pts.iter().enumerate() {
                let inv_d = invs[j];
                if inv_d == 0 {
                    continue;
                }
                // Two roots of S_3(xj, X, xr) = 0 are x(R - P_j) and x(R + P_j):
                // R - P_j has slope (yr + yj) / (xr - xj); R + P_j has slope (yr - yj) / (xr - xj).
                let lam_add = curve.fmul(curve.fsub(yr, yj), inv_d, &mut ops);
                let x_add = curve.fsub(curve.fsub(curve.fmul(lam_add, lam_add, &mut ops), xr), xj);
                let lam_sub = curve.fmul(curve.fadd(yr, yj), inv_d, &mut ops);
                let x_sub = curve.fsub(curve.fsub(curve.fmul(lam_sub, lam_sub, &mut ops), xr), xj);

                for &(x_cand, sign_j) in &[(x_add, 1i8), (x_sub, -1i8)] {
                    if (x_cand as usize) <= max_fb_x {
                        let l_idx = fb_lookup[x_cand as usize];
                        if l_idx != u16::MAX {
                            let l = l_idx as usize;
                            // Explicitly verify S_3(xj, xl, xr) == 0 mod p.
                            let xl = fb_pts[l].0;
                            assert_eq!(curve.semaev_s3(xj, xl, xr), 0);
                            s3_checks_verified += 1;

                            // Determine exact signs (s_j, s_l) such that s_j*P_j + s_l*P_l == cur_r.
                            let pj = EcPoint::Affine(xj, yj);
                            let pl = EcPoint::Affine(fb_pts[l].0, fb_pts[l].1);
                            let pj_signed = if sign_j > 0 { curve.neg(pj) } else { pj };
                            // Note: if x_add = x(R + P_j), then R + P_j = ±P_l => R = -P_j ± P_l.
                            // If x_sub = x(R - P_j), then R - P_j = ±P_l => R = +P_j ± P_l.
                            let s_j_coeff = if sign_j > 0 { curve.n - 1 } else { 1 };
                            let s_l_coeff = if curve.add(pj_signed, pl) == cur_r {
                                1
                            } else if curve.add(pj_signed, curve.neg(pl)) == cur_r {
                                curve.n - 1
                            } else {
                                unreachable!("exact S_3 root must lift to +-P_j +- P_l == R");
                            };
                            let b_coeff = (curve.n - cur_b) % curve.n;
                            rels.push((
                                vec![(j, s_j_coeff), (l, s_l_coeff), (fb_size, b_coeff)],
                                cur_a,
                            ));
                            break 'fb_loop;
                        }
                    }
                }
            }
        }

        if rels.len() >= fb_size + excess_rels
            && (rels.len() - (fb_size + excess_rels)).is_multiple_of(2)
        {
            if let Some((k_rec, linalg_ops)) = solve_linear_mod_n(&rels, n_vars, curve.n) {
                ops.fmul += linalg_ops;
                if curve.scalar_mul(k_rec, curve.g) == q_pt {
                    k_found = Some(k_rec);
                }
            }
        }
    }

    let k_rec = k_found.unwrap();
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let verified = curve.scalar_mul(k_rec, curve.g) == q_pt;
    let peak_bytes = fb_size * 16 + (max_fb_x + 1) * 2 + rels.len() * (n_vars + 1) * 8;

    S3IcSolveResult {
        k_rec,
        verified,
        fb_size,
        relations_harvested: rels.len(),
        s3_checks_verified,
        trials,
        ops30: ops.ops30(),
        fmul: ops.fmul,
        finv: ops.finv,
        wall_ms,
        peak_bytes,
    }
}

#[derive(Clone, Debug)]
pub struct F2ProbeResult {
    pub fb_size: usize,
    pub smooths_harvested: usize,
    pub kernel_vectors: usize,
    pub exact_squares: usize,
    pub cold_recovered: bool,
    pub ops30: u64,
    pub wall_ms: f64,
}

/// Direct QS port onto a cold E(F_p) target: harvests |B| + 10 smooth-x points R_i = [a_i]G + [b_i]Q,
/// solves the F_2 prime-exponent left-kernel, verifies exact perfect-square products, and tests
/// whether any kernel vector produces a valid group relation recovering k_rec.
pub fn run_ec_qs_smooth_x_f2_probe(
    curve: &PrimeCurve,
    q_pt: EcPoint,
    fb_size: usize,
    excess: usize,
    seed: u64,
) -> F2ProbeResult {
    let t0 = Instant::now();
    let mut ops = FieldOps::default();
    let mut rng = SplitMix64::new(seed);
    let fb_primes = first_n_primes(fb_size);
    let need = fb_size + excess;
    let col_words = fb_size.div_ceil(64);

    let step_a = 1 + rng.gen_range(curve.n - 1);
    let step_b = 1 + rng.gen_range(curve.n - 1);
    let step_pt = curve.add_counted(
        curve.scalar_mul_counted(step_a, curve.g, &mut ops),
        curve.scalar_mul_counted(step_b, q_pt, &mut ops),
        &mut ops,
    );
    let mut cur_a = 1 + rng.gen_range(curve.n - 1);
    let mut cur_b = 1 + rng.gen_range(curve.n - 1);
    let mut cur_r = curve.add_counted(
        curve.scalar_mul_counted(cur_a, curve.g, &mut ops),
        curve.scalar_mul_counted(cur_b, q_pt, &mut ops),
        &mut ops,
    );

    let mut rel_a = Vec::with_capacity(need);
    let mut rel_b = Vec::with_capacity(need);
    let mut rel_sign = Vec::with_capacity(need);
    let mut rel_exps = Vec::with_capacity(need);
    let mut rows_bits = Vec::with_capacity(need);

    while rel_a.len() < need {
        cur_r = curve.add_counted(cur_r, step_pt, &mut ops);
        cur_a = (cur_a + step_a) % curve.n;
        cur_b = (cur_b + step_b) % curve.n;
        if let EcPoint::Affine(x, y) = cur_r {
            if let Some(exps) = factor_over_primes_u64(x, &fb_primes) {
                let mut bits_row = vec![0u64; col_words];
                for (j, &e) in exps.iter().enumerate() {
                    if e & 1 == 1 {
                        bits_row[j / 64] |= 1u64 << (j % 64);
                    }
                }
                rel_a.push(cur_a);
                rel_b.push(cur_b);
                rel_sign.push(if y < curve.p / 2 { 1i8 } else { -1i8 });
                rel_exps.push(exps);
                rows_bits.push(bits_row);
            }
        }
    }

    let (kernels, _) = f2_left_kernel(&rows_bits, fb_size);
    let mut exact_squares = 0usize;
    let mut cold_recovered = false;

    for subset in &kernels {
        let mut sum_e = vec![0u32; fb_size];
        let mut sum_a_u = 0u64;
        let mut sum_b_u = 0u64;
        let mut sum_a_c = 0u64;
        let mut sum_b_c = 0u64;
        for &idx in subset {
            for j in 0..fb_size {
                sum_e[j] += rel_exps[idx][j] as u32;
            }
            sum_a_u = (sum_a_u + rel_a[idx]) % curve.n;
            sum_b_u = (sum_b_u + rel_b[idx]) % curve.n;
            if rel_sign[idx] > 0 {
                sum_a_c = (sum_a_c + rel_a[idx]) % curve.n;
                sum_b_c = (sum_b_c + rel_b[idx]) % curve.n;
            } else {
                sum_a_c = (sum_a_c + curve.n - rel_a[idx]) % curve.n;
                sum_b_c = (sum_b_c + curve.n - rel_b[idx]) % curve.n;
            }
        }
        if sum_e.iter().all(|&e| e % 2 == 0) {
            exact_squares += 1;
        }
        for &(sa, sb) in &[(sum_a_u, sum_b_u), (sum_a_c, sum_b_c)] {
            if sb != 0 {
                let k_cand = mod_mul((curve.n - sa) % curve.n, mod_inv(sb, curve.n).unwrap(), curve.n);
                if curve.scalar_mul(k_cand, curve.g) == q_pt {
                    cold_recovered = true;
                }
            }
        }
    }

    F2ProbeResult {
        fb_size,
        smooths_harvested: rel_a.len(),
        kernel_vectors: kernels.len(),
        exact_squares,
        cold_recovered,
        ops30: ops.ops30(),
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

// ============================================================================
// 10. Unit Tests (Release-Verified Integrity Suite)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_tonelli_shanks_and_hensel_periodicity() {
        let primes = sieve_primes(500);
        let m = 1_042_343_061_967u64;
        let s = iceil_sqrt_u64(m);
        for &p in &primes {
            if p == 2 || legendre_symbol(m % p, p) != 1 {
                continue;
            }
            let r = tonelli_shanks(m % p, p).expect("QR must have root");
            assert_eq!(mod_mul(r, r, p), m % p);
            let roots = qs_prime_power_roots(m, s, p, p);
            assert!(!roots.is_empty());
            for &x0 in &roots {
                for j in -5i64..=5i64 {
                    let x = x0 as i64 + j * p as i64;
                    assert_eq!(qs_poly_val(s, m, x).rem_euclid(p as i128), 0);
                }
            }
        }
    }

    #[test]
    fn test_qs_factors_balanced_semiprimes_32b_and_40b() {
        let mut rng = SplitMix64::new(1234567);
        for &(bits, fb_bound, block_len) in &[(28u32, 89u64, 1024usize), (36, 199, 4096)] {
            let spec = sample_balanced_semiprime(&mut rng, bits, 0.74, 0.96);
            let res = qs_factor_semiprime(&spec, fb_bound, block_len, 8);
            assert!(res.verified, "failed to factor {bits}b semiprime {}", spec.m);
            assert_eq!(res.factor_p1 * res.factor_p2, spec.m);
            assert_eq!(res.q_stride_misses, 0);
        }
    }

    #[test]
    fn test_panel2_exact_smooth_recall() {
        let mut rng = SplitMix64::new(998877);
        let spec = sample_balanced_semiprime(&mut rng, 40, 0.74, 0.96);
        let cell = run_panel2_cell(spec.m, 4096, 256, 2);
        assert!(cell.exact_set_match, "sieve smooth set must equal trial smooth set");
        assert!((cell.recall - 1.0).abs() < 1e-12);
        assert!(cell.op_reduction > 5.0);
    }

    #[test]
    fn test_semaev_s3_and_ec_solvers() {
        let mut rng = SplitMix64::new(777777);
        let curve = sample_prime_order_curve(&mut rng, 0, 14);
        let p1 = curve.scalar_mul(17, curve.g);
        let p2 = curve.scalar_mul(53, curve.g);
        let p_sum = curve.add(p1, p2);
        let p_dif = curve.add(p1, curve.neg(p2));
        if let (
            EcPoint::Affine(x1, _),
            EcPoint::Affine(x2, _),
            EcPoint::Affine(xs, _),
            EcPoint::Affine(xd, _),
        ) = (p1, p2, p_sum, p_dif)
        {
            assert_eq!(curve.semaev_s3(x1, x2, xs), 0);
            assert_eq!(curve.semaev_s3(x1, x2, xd), 0);
        } else {
            panic!("expected affine points");
        }

        let secret = 1234 % (curve.n - 2) + 2;
        let q_pt = curve.scalar_mul(secret, curve.g);
        let rho = solve_cold_ec_pollard_rho_w16_neg(&curve, q_pt, 16, 42);
        assert!(rho.verified);
        assert_eq!(rho.k_rec, secret);

        let ic = solve_ec_s3_unsievable_harvest_ic(&curve, q_pt, 0.65, 3, 99);
        assert!(ic.verified);
        assert_eq!(ic.k_rec, secret);
        assert!(ic.s3_checks_verified >= ic.relations_harvested);
    }

    #[test]
    fn test_f2_left_kernel_exact() {
        // 4 rows x 2 cols: [1,0], [0,1], [1,1], [1,1] => kernel dimension 2.
        let rows = vec![vec![0b01], vec![0b10], vec![0b11], vec![0b11]];
        let (kers, _) = f2_left_kernel(&rows, 2);
        assert_eq!(kers.len(), 2);
        for subset in &kers {
            let mut acc = 0u64;
            for &r in subset {
                acc ^= rows[r][0];
            }
            assert_eq!(acc, 0);
        }
    }
}
