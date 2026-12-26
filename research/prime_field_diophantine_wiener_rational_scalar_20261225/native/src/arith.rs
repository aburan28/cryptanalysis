//! Zero-dependency arithmetic, PRNG, primality, and minimal SEEDS.json parser.

use std::collections::BTreeMap;

/// Deterministic SplitMix64 PRNG (`splitmix64-v1`).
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

    /// Uniform integer in `[0, bound)` using rejection sampling (no modulo bias).
    pub fn gen_range_u64(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    /// Uniform integer in `[lo, hi]` inclusive.
    pub fn gen_inclusive_u64(&mut self, lo: u64, hi: u64) -> u64 {
        assert!(lo <= hi);
        if lo == 0 && hi == u64::MAX {
            return self.next_u64();
        }
        lo + self.gen_range_u64(hi - lo + 1)
    }
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u64;
    if x == 0 {
        x = 1;
    }
    while (x as u128) * (x as u128) > (n as u128) {
        x -= 1;
    }
    while ((x as u128) + 1) * ((x as u128) + 1) <= (n as u128) {
        x += 1;
    }
    x
}

pub fn isqrt_u128(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let shift = (128 - n.leading_zeros()).div_ceil(2);
    let mut x = 1u128 << shift;
    loop {
        let y = (x + n / x) >> 1;
        if y >= x {
            break;
        }
        x = y;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x
}

pub fn iroot4_u64(n: u64) -> u64 {
    isqrt_u64(isqrt_u64(n))
}

pub fn iroot4_u128(n: u128) -> u128 {
    isqrt_u128(isqrt_u128(n))
}

pub fn mul_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

pub fn add_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    (s % (m as u128)) as u64
}

pub fn sub_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn mod_pow_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = mul_mod_u64(res, base, m);
        }
        base = mul_mod_u64(base, base, m);
        exp >>= 1;
    }
    res
}

/// Extended Euclidean modular inverse modulo `m` (returns `None` if `gcd(a, m) != 1`).
pub fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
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

pub fn mod_inv_u128(a: u128, m: u128) -> Option<u128> {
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
    Some(t as u128)
}

/// Deterministic 12-base Miller-Rabin primality test (exact for all `u64`).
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
    let d = (n - 1) >> (n - 1).trailing_zeros();
    let s = (n - 1).trailing_zeros();
    'witness: for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = mod_pow_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod_u64(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Sample a random prime strictly inside `[2^(bits-1) + 1, 2^bits - 1]`.
pub fn sample_prime_bits(rng: &mut SplitMix64, bits: u32) -> u64 {
    assert!((4..=60).contains(&bits));
    let lo = (1u64 << (bits - 1)) | 1;
    let hi = (1u64 << bits) - 1;
    loop {
        let cand = rng.gen_inclusive_u64(lo, hi) | 1;
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Tonelli-Shanks square root modulo odd prime `p`.
pub fn mod_sqrt_prime(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if mod_pow_u64(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow_u64(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow_u64(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_u64(z, q, p);
    let mut t = mod_pow_u64(a, q, p);
    let mut r = mod_pow_u64(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod_u64(t, t, p);
        while tt != 1 {
            tt = mul_mod_u64(tt, tt, p);
            i += 1;
        }
        let b = mod_pow_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod_u64(b, b, p);
        t = mul_mod_u64(t, c, p);
        r = mul_mod_u64(r, b, p);
    }
    Some(r)
}

/// Ordinary least squares slope, intercept, R^2, and 95% CI on `(x, y)` pairs.
#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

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
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let r = y - (intercept + slope * x);
        sse += r * r;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let se_slope = if sxx > 0.0 && n > 2 {
        (sse / ((n - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    // Approximate t_{0.975, df} (exact for small df, 1.96 asymptotically).
    let t_crit = match n - 2 {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7 => 2.365,
        8 => 2.306,
        9 => 2.262,
        10..=15 => 2.160,
        16..=30 => 2.045,
        31..=60 => 2.000,
        _ => 1.960,
    };
    OlsFit {
        slope,
        r2,
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
    }
}

/// Minimal zero-dep JSON value parser sufficient for `SEEDS.json`.
#[derive(Clone, Debug)]
pub enum JsonVal {
    Str(String),
    Num(f64, Option<u64>),
    Arr(Vec<JsonVal>),
    Obj(BTreeMap<String, JsonVal>),
}

impl JsonVal {
    pub fn as_obj(&self) -> &BTreeMap<String, JsonVal> {
        match self {
            JsonVal::Obj(m) => m,
            _ => panic!("expected JSON object"),
        }
    }
    pub fn as_arr(&self) -> &[JsonVal] {
        match self {
            JsonVal::Arr(v) => v,
            _ => panic!("expected JSON array"),
        }
    }
    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Num(_, Some(u)) => *u,
            JsonVal::Num(f, None) => *f as u64,
            _ => panic!("expected JSON u64"),
        }
    }
    pub fn as_f64(&self) -> f64 {
        match self {
            JsonVal::Num(f, _) => *f,
            _ => panic!("expected JSON f64"),
        }
    }
    pub fn as_str(&self) -> &str {
        match self {
            JsonVal::Str(s) => s,
            _ => panic!("expected JSON string"),
        }
    }
}

pub fn parse_json(src: &str) -> JsonVal {
    let bytes = src.as_bytes();
    let mut pos = 0usize;
    let val = parse_val(bytes, &mut pos);
    skip_ws(bytes, &mut pos);
    assert_eq!(pos, bytes.len(), "trailing bytes in JSON");
    val
}

fn skip_ws(b: &[u8], pos: &mut usize) {
    while *pos < b.len() && matches!(b[*pos], b' ' | b'\n' | b'\r' | b'\t') {
        *pos += 1;
    }
}

fn parse_val(b: &[u8], pos: &mut usize) -> JsonVal {
    skip_ws(b, pos);
    match b[*pos] {
        b'{' => parse_obj(b, pos),
        b'[' => parse_arr(b, pos),
        b'"' => JsonVal::Str(parse_str(b, pos)),
        _ => parse_num(b, pos),
    }
}

fn parse_obj(b: &[u8], pos: &mut usize) -> JsonVal {
    *pos += 1;
    let mut map = BTreeMap::new();
    skip_ws(b, pos);
    if b[*pos] == b'}' {
        *pos += 1;
        return JsonVal::Obj(map);
    }
    loop {
        skip_ws(b, pos);
        let k = parse_str(b, pos);
        skip_ws(b, pos);
        assert_eq!(b[*pos], b':');
        *pos += 1;
        let v = parse_val(b, pos);
        map.insert(k, v);
        skip_ws(b, pos);
        if b[*pos] == b',' {
            *pos += 1;
        } else {
            assert_eq!(b[*pos], b'}');
            *pos += 1;
            break;
        }
    }
    JsonVal::Obj(map)
}

fn parse_arr(b: &[u8], pos: &mut usize) -> JsonVal {
    *pos += 1;
    let mut arr = Vec::new();
    skip_ws(b, pos);
    if b[*pos] == b']' {
        *pos += 1;
        return JsonVal::Arr(arr);
    }
    loop {
        arr.push(parse_val(b, pos));
        skip_ws(b, pos);
        if b[*pos] == b',' {
            *pos += 1;
        } else {
            assert_eq!(b[*pos], b']');
            *pos += 1;
            break;
        }
    }
    JsonVal::Arr(arr)
}

fn parse_str(b: &[u8], pos: &mut usize) -> String {
    assert_eq!(b[*pos], b'"');
    *pos += 1;
    let start = *pos;
    while b[*pos] != b'"' {
        assert!(*pos < b.len());
        *pos += 1;
    }
    let s = std::str::from_utf8(&b[start..*pos]).unwrap().to_string();
    *pos += 1;
    s
}

fn parse_num(b: &[u8], pos: &mut usize) -> JsonVal {
    let start = *pos;
    while *pos < b.len() && !matches!(b[*pos], b',' | b'}' | b']' | b' ' | b'\n' | b'\r' | b'\t') {
        *pos += 1;
    }
    let s = std::str::from_utf8(&b[start..*pos]).unwrap();
    let u = s.parse::<u64>().ok();
    let f = s.parse::<f64>().unwrap();
    JsonVal::Num(f, u)
}
